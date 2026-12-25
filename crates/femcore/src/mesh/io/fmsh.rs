//! `.fmsh`: a compact, lossless, self-checking binary format for mixed-cell meshes and results.
//!
//! One file holds the mesh and, optionally, any number of result steps (time or frequency) with
//! named point or cell fields, so nothing else is needed next to it and the mesh is stored once.
//! Every array is lossless (floats round-trip bit for bit, including NaN payloads and `-0.0`) and
//! is stored with whichever coding is smallest. A CRC-32 catches truncation and corruption.
//!
//! Layout (little endian; `varint` = LEB128, `zigzag` = signed to unsigned):
//!
//! ```text
//! "FMSH" version:u8(=2) D:u8 | n_points n_cells n_facets n_steps (varint)
//! points   : per axis an f64 array (below)
//! cells    : block(run-length (cell type code, count)); block(connectivity: first node as zigzag
//!            delta against the previous cell's first node, other nodes as zigzag deltas against the
//!            cell's first node); block(run-length labels)
//! facets   : block(run-length node counts); block(connectivity as above); block(run-length labels)
//! steps    : per step value:f64, n_fields (varint), then per field: name (varint length + UTF-8),
//!            location (0 point, 1 cell), components:u8, f64 array of components * count values
//! crc32    : u32 over everything before it
//!
//! block    : tag:u8 (0 raw, 1 order-0 range coder, 2 order-1 range coder) raw_len (varint)
//!            [comp_len (varint)] bytes          -- the smallest of the three is kept
//! f64 array: flag:u8 then, whichever is smallest after block coding:
//!            0 byte planes (plane j holds byte j of every value; the exponent planes of smooth or
//!              structured data are nearly constant and collapse); 1 Gorilla-style XOR with the
//!              previous value (control byte 0xFF for "same", else lead_zero_bytes << 3 | (len-1),
//!              followed by the `len` significant bytes); 2 dictionary (count, distinct values in
//!              order of first appearance as byte planes, then one varint index per value)
//! ```
//!
//! Unstructured coordinates and solution values are essentially random in their low mantissa
//! bytes, so the gain there is bounded by the sign/exponent/top-mantissa bytes (about 15-25 %);
//! indices, labels, cell types and structured coordinates compress much better. Nothing is lossy.

use super::entropy::{self, Model};
use crate::hp::geom::{
    cell_interior_node_count, edge_interior_node_count, quad_face_interior_node_count,
    tri_face_interior_node_count,
};
use crate::hp::MAX_HP_ORDER;
use crate::mesh::cells::{sorted_tri_key, CellMesh, CellType, HighOrderGeom};

const MAGIC: &[u8; 4] = b"FMSH";
const VERSION_V2: u8 = 2;
const VERSION_V3: u8 = 3;
const VERSION_V4: u8 = 4;

/// Hard upper bound on a single decompressed block (`512 MiB`) to prevent OOM DoS on crafted inputs.
const MAX_BLOCK_RAW_BYTES: usize = 512 * 1024 * 1024;
/// Initial pre-allocation cap before stream payloads are verified.
const SAFE_PREALLOC_CAP: usize = 65_536;

#[inline]
fn max_decomp_bytes(rem: usize) -> usize {
    rem.saturating_mul(1 << 14)
        .saturating_add(64)
        .min(MAX_BLOCK_RAW_BYTES)
}

fn put_varint(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push((v as u8 & 0x7F) | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

fn zigzag(v: i64) -> u64 {
    ((v << 1) ^ (v >> 63)) as u64
}

fn unzigzag(u: u64) -> i64 {
    ((u >> 1) as i64) ^ -((u & 1) as i64)
}

/// CRC-32 (IEEE, reflected, polynomial 0xEDB88320), bitwise implementation.
pub fn crc32(data: &[u8]) -> u32 {
    let mut crc = 0xFFFF_FFFFu32;
    for &b in data {
        crc ^= b as u32;
        for _ in 0..8 {
            crc = if crc & 1 != 0 {
                (crc >> 1) ^ 0xEDB8_8320
            } else {
                crc >> 1
            };
        }
    }
    !crc
}

struct Reader<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Reader<'a> {
    #[inline]
    fn remaining(&self) -> usize {
        self.b.len().saturating_sub(self.i)
    }

    fn byte(&mut self) -> Result<u8, String> {
        let v = *self.b.get(self.i).ok_or("unexpected end of data")?;
        self.i += 1;
        Ok(v)
    }

    fn varint(&mut self) -> Result<u64, String> {
        let (mut v, mut shift) = (0u64, 0u32);
        loop {
            let b = self.byte()?;
            let payload = (b & 0x7F) as u64;
            if shift == 63 && payload > 1 {
                return Err("varint overflow".into());
            }
            v |= payload << shift;
            if b & 0x80 == 0 {
                return Ok(v);
            }
            shift += 7;
            if shift > 63 {
                return Err("varint too long".into());
            }
        }
    }

    fn varint_usize(&mut self) -> Result<usize, String> {
        usize::try_from(self.varint()?).map_err(|_| "varint overflows usize".into())
    }

    fn bytes(&mut self, n: usize) -> Result<&'a [u8], String> {
        let end = self.i.checked_add(n).ok_or("slice length overflow")?;
        let s = self.b.get(self.i..end).ok_or("unexpected end of data")?;
        self.i = end;
        Ok(s)
    }
}

/// Where a field lives.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Location {
    Point,
    Cell,
}

/// A named array of `components` values per point or per cell (component-major per entity:
/// `data[entity * components + c]`).
#[derive(Clone, Debug, PartialEq)]
pub struct Field {
    pub name: String,
    pub location: Location,
    pub components: usize,
    pub data: Vec<f64>,
}

impl Field {
    pub fn scalar_on_points(name: &str, data: Vec<f64>) -> Self {
        Field {
            name: name.into(),
            location: Location::Point,
            components: 1,
            data,
        }
    }
    pub fn scalar_on_cells(name: &str, data: Vec<f64>) -> Self {
        Field {
            name: name.into(),
            location: Location::Cell,
            components: 1,
            data,
        }
    }
}

/// Fields at one time / frequency / iteration value.
#[derive(Clone, Debug, PartialEq)]
pub struct Step {
    pub value: f64,
    pub fields: Vec<Field>,
}

/// A mesh with optional result steps.
#[derive(Clone, Debug)]
pub struct Dataset<const D: usize> {
    pub mesh: CellMesh<D>,
    pub steps: Vec<Step>,
}

fn put_block(out: &mut Vec<u8>, data: &[u8]) {
    let o0 = entropy::compress(data, Model::Order0);
    let o1 = entropy::compress(data, Model::Order1);
    let (tag, best) = if o1.len() <= o0.len() {
        (2u8, &o1)
    } else {
        (1u8, &o0)
    };
    if best.len() + 2 < data.len() {
        out.push(tag);
        put_varint(out, data.len() as u64);
        put_varint(out, best.len() as u64);
        out.extend_from_slice(best);
    } else {
        out.push(0);
        put_varint(out, data.len() as u64);
        out.extend_from_slice(data);
    }
}

fn get_block_bounded(r: &mut Reader, max_raw: usize) -> Result<Vec<u8>, String> {
    let cap = max_raw.min(MAX_BLOCK_RAW_BYTES);
    let tag = r.byte()?;
    let raw_len = r.varint_usize()?;
    if raw_len > cap {
        return Err("block length exceeds bound".into());
    }
    match tag {
        0 => Ok(r.bytes(raw_len)?.to_vec()),
        1 | 2 => {
            let cl = r.varint_usize()?;
            let body = r.bytes(cl)?;
            // Range coder expansion bound + caller bound before allocating `raw_len` bytes.
            let coder_limit = cl
                .checked_mul(1 << 14)
                .and_then(|x| x.checked_add(64))
                .unwrap_or(usize::MAX);
            if raw_len > coder_limit {
                return Err("implausible block length".into());
            }
            Ok(entropy::decompress(
                body,
                raw_len,
                if tag == 1 {
                    Model::Order0
                } else {
                    Model::Order1
                },
            ))
        }
        t => Err(format!("unknown block tag {t}")),
    }
}

fn planes(bits: &[u64]) -> Vec<u8> {
    let n = bits.len();
    let total = n.checked_mul(8).expect("plane buffer size overflow");
    let mut out = vec![0u8; total];
    for (i, b) in bits.iter().enumerate() {
        for (j, byte) in b.to_le_bytes().into_iter().enumerate() {
            out[j * n + i] = byte;
        }
    }
    out
}

fn unplane(bytes: &[u8], n: usize) -> Result<Vec<u64>, String> {
    let expected = n.checked_mul(8).ok_or("byte-plane length overflow")?;
    if bytes.len() != expected {
        return Err("byte-plane length mismatch".into());
    }
    Ok((0..n)
        .map(|i| u64::from_le_bytes(std::array::from_fn(|j| bytes[j * n + i])))
        .collect())
}

fn put_f64s(out: &mut Vec<u8>, vals: &[f64]) {
    let bits: Vec<u64> = vals.iter().map(|v| v.to_bits()).collect();
    // 0: byte planes
    let mut a = vec![0u8];
    put_block(&mut a, &planes(&bits));
    // 1: XOR with previous
    let mut g = Vec::new();
    let mut prev = 0u64;
    for &b in &bits {
        let x = b ^ prev;
        prev = b;
        if x == 0 {
            g.push(0xFF);
        } else {
            let lz = (x.leading_zeros() / 8) as u8;
            let tz = (x.trailing_zeros() / 8) as u8;
            let len = 8 - lz - tz;
            g.push((lz << 3) | (len - 1));
            g.extend_from_slice(&(x >> (8 * tz as u32)).to_le_bytes()[..len as usize]);
        }
    }
    let mut b = vec![1u8];
    put_block(&mut b, &g);
    // 2: dictionary (only worth building when values repeat)
    let mut best = if b.len() < a.len() { b } else { a };
    let mut index: std::collections::HashMap<u64, u64> = std::collections::HashMap::new();
    let mut table: Vec<u64> = Vec::new();
    let mut idx: Vec<u8> = Vec::new();
    for &bt in &bits {
        let k = *index.entry(bt).or_insert_with(|| {
            table.push(bt);
            table.len() as u64 - 1
        });
        put_varint(&mut idx, k);
        if table.len() * 2 > bits.len() + 16 {
            break;
        }
    }
    if table.len() * 2 <= bits.len() + 16 {
        let mut d = vec![2u8];
        put_varint(&mut d, table.len() as u64);
        put_block(&mut d, &planes(&table));
        put_block(&mut d, &idx);
        if d.len() < best.len() {
            best = d;
        }
    }
    out.extend_from_slice(&best);
}

fn get_f64s(r: &mut Reader, n: usize) -> Result<Vec<f64>, String> {
    match r.byte()? {
        0 => {
            let byte_len = n.checked_mul(8).ok_or("f64 byte-plane size overflow")?;
            Ok(unplane(&get_block_bounded(r, byte_len)?, n)?
                .into_iter()
                .map(f64::from_bits)
                .collect())
        }
        1 => {
            let max_stream = n.saturating_mul(9).max(64);
            let stream = get_block_bounded(r, max_stream)?;
            if stream.len() < n {
                return Err("unexpected end of coordinate stream".into());
            }
            let mut s = Reader { b: &stream, i: 0 };
            let mut out = Vec::with_capacity(n);
            let mut prev = 0u64;
            for _ in 0..n {
                let c = s.byte()?;
                let x = if c == 0xFF {
                    0
                } else {
                    let (lz, len) = ((c >> 3) as u32, (c & 7) as usize + 1);
                    if lz as usize + len > 8 {
                        return Err("corrupt control byte".into());
                    }
                    let tz = 8 - lz - len as u32;
                    let mut buf = [0u8; 8];
                    buf[..len].copy_from_slice(s.bytes(len)?);
                    u64::from_le_bytes(buf) << (8 * tz)
                };
                prev ^= x;
                out.push(f64::from_bits(prev));
            }
            if s.i != stream.len() {
                return Err("trailing bytes in coordinate stream".into());
            }
            Ok(out)
        }
        2 => {
            let nt = r.varint_usize()?;
            if nt > n {
                return Err("dictionary larger than array".into());
            }
            if n > 0 && nt == 0 {
                return Err("empty dictionary for non-empty array".into());
            }
            let table_bytes = nt
                .checked_mul(8)
                .ok_or("dictionary byte-plane size overflow")?;
            let table = unplane(&get_block_bounded(r, table_bytes)?, nt)?;
            let stream = get_block_bounded(r, n.saturating_mul(10).max(64))?;
            if stream.len() < n {
                return Err("unexpected end of dictionary stream".into());
            }
            let mut s = Reader { b: &stream, i: 0 };
            let mut out = Vec::with_capacity(n);
            for _ in 0..n {
                let k = s.varint_usize()?;
                out.push(f64::from_bits(
                    *table.get(k).ok_or("dictionary index out of range")?,
                ));
            }
            if s.i != stream.len() {
                return Err("trailing bytes in dictionary stream".into());
            }
            Ok(out)
        }
        f => Err(format!("unknown f64 array flag {f}")),
    }
}

fn put_runs(out: &mut Vec<u8>, vals: impl Iterator<Item = i64>) {
    let mut runs: Vec<(i64, u64)> = Vec::new();
    for v in vals {
        match runs.last_mut() {
            Some((x, n)) if *x == v => *n += 1,
            _ => runs.push((v, 1)),
        }
    }
    let mut s = Vec::new();
    put_varint(&mut s, runs.len() as u64);
    for (v, n) in runs {
        put_varint(&mut s, zigzag(v));
        put_varint(&mut s, n);
    }
    put_block(out, &s);
}

fn get_runs(r: &mut Reader, n: usize) -> Result<Vec<i64>, String> {
    let max_stream = n.saturating_mul(20).saturating_add(16);
    let stream = get_block_bounded(r, max_stream)?;
    let mut s = Reader { b: &stream, i: 0 };
    let nr = s.varint_usize()?;
    if nr > s.remaining() / 2 {
        return Err("implausible run count".into());
    }
    let mut out = Vec::with_capacity(n.min(SAFE_PREALLOC_CAP));
    for _ in 0..nr {
        let v = unzigzag(s.varint()?);
        let c = s.varint_usize()?;
        let new_len = out.len().checked_add(c).ok_or("run-length overflow")?;
        if new_len > n {
            return Err("run-length overflow".into());
        }
        out.extend(std::iter::repeat_n(v, c));
    }
    if out.len() != n || s.i != stream.len() {
        return Err("run-length size mismatch".into());
    }
    Ok(out)
}

fn put_conn(out: &mut Vec<u8>, conn: &[u32], offsets: &[u32]) {
    let mut s = Vec::new();
    let mut prev_first = 0i64;
    for w in offsets.windows(2) {
        let vs = &conn[w[0] as usize..w[1] as usize];
        let first = vs[0] as i64;
        put_varint(&mut s, zigzag(first - prev_first));
        prev_first = first;
        for &v in &vs[1..] {
            put_varint(&mut s, zigzag(v as i64 - first));
        }
    }
    put_block(out, &s);
}

fn get_conn(r: &mut Reader, sizes: &[usize], n_points: usize) -> Result<Vec<u32>, String> {
    let total_conn = sizes
        .iter()
        .try_fold(0usize, |acc, &sz| acc.checked_add(sz))
        .ok_or("connectivity length overflow")?;
    let _ = u32::try_from(total_conn).map_err(|_| "connectivity exceeds u32 offsets")?;
    let stream = get_block_bounded(r, total_conn.saturating_mul(10).max(64))?;
    if stream.len() < total_conn {
        return Err("unexpected end of connectivity stream".into());
    }
    let mut s = Reader { b: &stream, i: 0 };
    let mut conn = Vec::with_capacity(total_conn);
    let mut prev_first = 0i64;
    for &sz in sizes {
        if sz == 0 {
            return Err("empty connectivity entry".into());
        }
        let first = prev_first
            .checked_add(unzigzag(s.varint()?))
            .ok_or("connectivity delta overflow")?;
        prev_first = first;
        let first_u32 = u32::try_from(first).map_err(|_| "vertex id out of range")?;
        if first_u32 as usize >= n_points {
            return Err("vertex id out of range".into());
        }
        conn.push(first_u32);
        for _ in 1..sz {
            let v_i64 = first
                .checked_add(unzigzag(s.varint()?))
                .ok_or("connectivity delta overflow")?;
            let v_u32 = u32::try_from(v_i64).map_err(|_| "vertex id out of range")?;
            if v_u32 as usize >= n_points {
                return Err("vertex id out of range".into());
            }
            conn.push(v_u32);
        }
    }
    if s.i != stream.len() {
        return Err("trailing bytes in connectivity".into());
    }
    Ok(conn)
}

fn offsets_of(sizes: &[usize]) -> Result<Vec<u32>, String> {
    let mut out = Vec::with_capacity(sizes.len().checked_add(1).ok_or("offset table overflow")?);
    let mut acc = 0u32;
    out.push(0);
    for &n in sizes {
        let step = u32::try_from(n).map_err(|_| "offset step overflow")?;
        acc = acc.checked_add(step).ok_or("offset sum overflow")?;
        out.push(acc);
    }
    Ok(out)
}

/// Encode a mesh without results.
pub fn encode<const D: usize>(m: &CellMesh<D>) -> Vec<u8> {
    encode_steps(m, &[])
}

/// Encode a mesh with result steps. Uses v2 for straight meshes, v3 when order-2 curved metadata
/// (`edge_nodes`, `qp_edges`, or `quad_face_nodes`) is present, and v4 when non-empty `ho_geom`
/// (`p > 2`) is present. Panics if a field's length does not match its location.
pub fn encode_steps<const D: usize>(m: &CellMesh<D>, steps: &[Step]) -> Vec<u8> {
    let ho_opt = m.ho_geom.as_ref().filter(|h| !h.is_empty());
    let has_ho = ho_opt.is_some();
    let has_curved_meta = has_ho
        || !m.edge_nodes.is_empty()
        || !m.qp_edges.is_empty()
        || !m.quad_face_nodes.is_empty();
    let mut o = Vec::new();
    o.extend_from_slice(MAGIC);
    o.push(if has_ho {
        VERSION_V4
    } else if has_curved_meta {
        VERSION_V3
    } else {
        VERSION_V2
    });
    o.push(D as u8);
    put_varint(&mut o, m.n_points() as u64);
    put_varint(&mut o, m.n_cells() as u64);
    put_varint(&mut o, m.n_facets() as u64);
    put_varint(&mut o, steps.len() as u64);
    for a in 0..D {
        let col: Vec<f64> = m.points.iter().map(|p| p[a]).collect();
        put_f64s(&mut o, &col);
    }
    put_runs(&mut o, m.types.iter().map(|t| t.code() as i64));
    put_conn(&mut o, &m.conn, &m.offsets);
    put_runs(&mut o, m.label.iter().map(|&l| l as i64));
    put_runs(&mut o, (0..m.n_facets()).map(|f| m.facet(f).len() as i64));
    put_conn(&mut o, &m.facet_conn, &m.facet_offsets);
    put_runs(&mut o, m.facet_label.iter().map(|&l| l as i64));
    if has_curved_meta {
        put_varint(&mut o, m.edge_nodes.len() as u64);
        if !m.edge_nodes.is_empty() {
            let mut en_conn = Vec::with_capacity(m.edge_nodes.len() * 2);
            for &(pr, _) in &m.edge_nodes {
                en_conn.extend_from_slice(&pr);
            }
            let en_off = offsets_of(&vec![2; m.edge_nodes.len()]).expect("edge_nodes offsets");
            put_conn(&mut o, &en_conn, &en_off);
            for a in 0..D {
                let col: Vec<f64> = m.edge_nodes.iter().map(|&(_, p)| p[a]).collect();
                put_f64s(&mut o, &col);
            }
        }
        put_varint(&mut o, m.qp_edges.len() as u64);
        if !m.qp_edges.is_empty() {
            let mut qp_conn = Vec::with_capacity(m.qp_edges.len() * 2);
            for &pr in &m.qp_edges {
                qp_conn.extend_from_slice(&pr);
            }
            let qp_off = offsets_of(&vec![2; m.qp_edges.len()]).expect("qp_edges offsets");
            put_conn(&mut o, &qp_conn, &qp_off);
        }
        put_varint(&mut o, m.quad_face_nodes.len() as u64);
        if !m.quad_face_nodes.is_empty() {
            let mut qf_conn = Vec::with_capacity(m.quad_face_nodes.len() * 4);
            for &(q, _) in &m.quad_face_nodes {
                qf_conn.extend_from_slice(&q);
            }
            let qf_off =
                offsets_of(&vec![4; m.quad_face_nodes.len()]).expect("quad_face_nodes offsets");
            put_conn(&mut o, &qf_conn, &qf_off);
            for a in 0..D {
                let col: Vec<f64> = m.quad_face_nodes.iter().map(|&(_, p)| p[a]).collect();
                put_f64s(&mut o, &col);
            }
        }
    }
    if let Some(ho) = ho_opt {
        o.push(ho.max_order);

        put_varint(&mut o, ho.edge_nodes.len() as u64);
        if !ho.edge_nodes.is_empty() {
            let mut conn = Vec::with_capacity(ho.edge_nodes.len() * 2);
            let mut flat: Vec<[f64; D]> = Vec::new();
            for (pr, ord, pts) in &ho.edge_nodes {
                let p = *ord as usize;
                assert!(
                    (2..=MAX_HP_ORDER).contains(&p),
                    "ho edge order {ord} out of range 2..={MAX_HP_ORDER}"
                );
                assert_eq!(pts.len(), edge_interior_node_count(p));
                conn.extend_from_slice(pr);
                flat.extend_from_slice(pts);
            }
            let off = offsets_of(&vec![2; ho.edge_nodes.len()]).expect("ho edge offsets");
            put_conn(&mut o, &conn, &off);
            put_runs(&mut o, ho.edge_nodes.iter().map(|(_, ord, _)| *ord as i64));
            for a in 0..D {
                let col: Vec<f64> = flat.iter().map(|p| p[a]).collect();
                put_f64s(&mut o, &col);
            }
        }

        put_varint(&mut o, ho.tri_face_nodes.len() as u64);
        if !ho.tri_face_nodes.is_empty() {
            let mut conn = Vec::with_capacity(ho.tri_face_nodes.len() * 3);
            let mut flat: Vec<[f64; D]> = Vec::new();
            for (tr, ord, pts) in &ho.tri_face_nodes {
                let p = *ord as usize;
                assert!(
                    (3..=MAX_HP_ORDER).contains(&p),
                    "ho tri face order {ord} out of range 3..={MAX_HP_ORDER}"
                );
                assert_eq!(pts.len(), tri_face_interior_node_count(p));
                conn.extend_from_slice(tr);
                flat.extend_from_slice(pts);
            }
            let off = offsets_of(&vec![3; ho.tri_face_nodes.len()]).expect("ho tri face offsets");
            put_conn(&mut o, &conn, &off);
            put_runs(
                &mut o,
                ho.tri_face_nodes.iter().map(|(_, ord, _)| *ord as i64),
            );
            for a in 0..D {
                let col: Vec<f64> = flat.iter().map(|p| p[a]).collect();
                put_f64s(&mut o, &col);
            }
        }

        put_varint(&mut o, ho.quad_face_nodes.len() as u64);
        if !ho.quad_face_nodes.is_empty() {
            let mut conn = Vec::with_capacity(ho.quad_face_nodes.len() * 4);
            let mut flat: Vec<[f64; D]> = Vec::new();
            for (qf, ord, pts) in &ho.quad_face_nodes {
                let p = *ord as usize;
                assert!(
                    (2..=MAX_HP_ORDER).contains(&p),
                    "ho quad face order {ord} out of range 2..={MAX_HP_ORDER}"
                );
                assert_eq!(pts.len(), quad_face_interior_node_count(p));
                conn.extend_from_slice(qf);
                flat.extend_from_slice(pts);
            }
            let off = offsets_of(&vec![4; ho.quad_face_nodes.len()]).expect("ho quad face offsets");
            put_conn(&mut o, &conn, &off);
            put_runs(
                &mut o,
                ho.quad_face_nodes.iter().map(|(_, ord, _)| *ord as i64),
            );
            for a in 0..D {
                let col: Vec<f64> = flat.iter().map(|p| p[a]).collect();
                put_f64s(&mut o, &col);
            }
        }

        put_varint(&mut o, ho.cell_nodes.len() as u64);
        if !ho.cell_nodes.is_empty() {
            let mut flat: Vec<[f64; D]> = Vec::new();
            for &(cid, ord, ref pts) in &ho.cell_nodes {
                let ct = m.types[cid as usize];
                let p = ord as usize;
                let need = cell_interior_node_count(ct, p);
                assert!(
                    need > 0 && p <= MAX_HP_ORDER,
                    "ho cell {cid} ({ct:?}) order {ord} has no interior nodes or is out of range"
                );
                assert_eq!(pts.len(), need);
                flat.extend_from_slice(pts);
            }
            put_runs(&mut o, ho.cell_nodes.iter().map(|(cid, _, _)| *cid as i64));
            put_runs(&mut o, ho.cell_nodes.iter().map(|(_, ord, _)| *ord as i64));
            for a in 0..D {
                let col: Vec<f64> = flat.iter().map(|p| p[a]).collect();
                put_f64s(&mut o, &col);
            }
        }
    }
    for s in steps {
        o.extend_from_slice(&s.value.to_bits().to_le_bytes());
        put_varint(&mut o, s.fields.len() as u64);
        for f in &s.fields {
            let count = if f.location == Location::Point {
                m.n_points()
            } else {
                m.n_cells()
            };
            let expected = count
                .checked_mul(f.components)
                .expect("field length overflow");
            assert_eq!(
                f.data.len(),
                expected,
                "field {:?} has the wrong length",
                f.name
            );
            assert!((1..=255).contains(&f.components));
            put_varint(&mut o, f.name.len() as u64);
            o.extend_from_slice(f.name.as_bytes());
            o.push(if f.location == Location::Point { 0 } else { 1 });
            o.push(f.components as u8);
            put_f64s(&mut o, &f.data);
        }
    }
    let crc = crc32(&o);
    o.extend_from_slice(&crc.to_le_bytes());
    o
}

/// Decode a mesh (results, if any, are ignored), verifying the checksum.
pub fn decode<const D: usize>(bytes: &[u8]) -> Result<CellMesh<D>, String> {
    Ok(decode_dataset::<D>(bytes)?.mesh)
}

/// Decode a mesh and its result steps, verifying the checksum.
pub fn decode_dataset<const D: usize>(bytes: &[u8]) -> Result<Dataset<D>, String> {
    if D != 2 && D != 3 {
        return Err(format!("unsupported mesh dimension {D}"));
    }
    if bytes.len() < 4 + 2 + 4 {
        return Err("too short".into());
    }
    let (body, tail) = bytes.split_at(bytes.len() - 4);
    if crc32(body) != u32::from_le_bytes(tail.try_into().unwrap()) {
        return Err("checksum mismatch".into());
    }
    let mut r = Reader { b: body, i: 0 };
    if r.bytes(4)? != MAGIC {
        return Err("bad magic".into());
    }
    let version = r.byte()?;
    if version != VERSION_V2 && version != VERSION_V3 && version != VERSION_V4 {
        return Err("unsupported version".into());
    }
    if r.byte()? as usize != D {
        return Err("dimension mismatch".into());
    }
    let (np, nc, nf, ns) = (
        r.varint_usize()?,
        r.varint_usize()?,
        r.varint_usize()?,
        r.varint_usize()?,
    );
    // Validate entity counts against remaining compressed bytes BEFORE allocating mesh/step arrays.
    let max_entities = max_decomp_bytes(r.remaining());
    if np > max_entities || nc > max_entities / 3 || nf > max_entities || ns > r.remaining() / 9 {
        return Err("implausible header entity count".into());
    }
    let axes: Vec<Vec<f64>> = (0..D)
        .map(|_| get_f64s(&mut r, np))
        .collect::<Result<_, _>>()?;
    let mut m = CellMesh::<D>::new();
    m.points = (0..np)
        .map(|i| std::array::from_fn(|a| axes[a][i]))
        .collect();
    m.types = get_runs(&mut r, nc)?
        .into_iter()
        .map(|c| {
            u8::try_from(c)
                .ok()
                .and_then(CellType::from_code)
                .filter(|t| t.dim() == D)
                .ok_or_else(|| "bad cell type".to_string())
        })
        .collect::<Result<_, _>>()?;
    let sizes: Vec<usize> = m.types.iter().map(|t| t.nv()).collect();
    m.conn = get_conn(&mut r, &sizes, np)?;
    m.offsets = offsets_of(&sizes)?;
    m.label = get_runs(&mut r, nc)?
        .into_iter()
        .map(|v| i32::try_from(v).map_err(|_| "cell label out of i32 range".to_string()))
        .collect::<Result<_, _>>()?;
    let fsizes: Vec<usize> = get_runs(&mut r, nf)?
        .into_iter()
        .map(|v| {
            let sz = usize::try_from(v)
                .map_err(|_| "negative or overflowing facet node count".to_string())?;
            if !(1..=16).contains(&sz) {
                return Err(format!("invalid facet node count {sz}"));
            }
            Ok(sz)
        })
        .collect::<Result<_, _>>()?;
    m.facet_conn = get_conn(&mut r, &fsizes, np)?;
    m.facet_offsets = offsets_of(&fsizes)?;
    m.facet_label = get_runs(&mut r, nf)?
        .into_iter()
        .map(|v| i32::try_from(v).map_err(|_| "facet label out of i32 range".to_string()))
        .collect::<Result<_, _>>()?;
    if version == VERSION_V3 || version == VERSION_V4 {
        let n_en = r.varint_usize()?;
        if n_en > max_decomp_bytes(r.remaining()) {
            return Err("implausible curved edge_nodes count".into());
        }
        if n_en > 0 {
            let en_conn = get_conn(&mut r, &vec![2; n_en], np)?;
            let en_axes: Vec<Vec<f64>> = (0..D)
                .map(|_| get_f64s(&mut r, n_en))
                .collect::<Result<_, _>>()?;
            m.edge_nodes = (0..n_en)
                .map(|i| {
                    let a = en_conn[2 * i];
                    let b = en_conn[2 * i + 1];
                    ([a.min(b), a.max(b)], std::array::from_fn(|k| en_axes[k][i]))
                })
                .collect();
        }
        let n_qp = r.varint_usize()?;
        if n_qp > max_decomp_bytes(r.remaining()) {
            return Err("implausible qp_edges count".into());
        }
        if n_qp > 0 {
            let qp_conn = get_conn(&mut r, &vec![2; n_qp], np)?;
            m.qp_edges = (0..n_qp)
                .map(|i| {
                    let a = qp_conn[2 * i];
                    let b = qp_conn[2 * i + 1];
                    [a.min(b), a.max(b)]
                })
                .collect();
        }
        let n_qf = r.varint_usize()?;
        if n_qf > max_decomp_bytes(r.remaining()) {
            return Err("implausible curved quad_face_nodes count".into());
        }
        if n_qf > 0 {
            let qf_conn = get_conn(&mut r, &vec![4; n_qf], np)?;
            let qf_axes: Vec<Vec<f64>> = (0..D)
                .map(|_| get_f64s(&mut r, n_qf))
                .collect::<Result<_, _>>()?;
            m.quad_face_nodes = (0..n_qf)
                .map(|i| {
                    let q = crate::mesh::cells::canonical_quad_face([
                        qf_conn[4 * i],
                        qf_conn[4 * i + 1],
                        qf_conn[4 * i + 2],
                        qf_conn[4 * i + 3],
                    ]);
                    (q, std::array::from_fn(|k| qf_axes[k][i]))
                })
                .collect();
        }
    }
    if version == VERSION_V4 {
        let max_order = r.byte()?;
        if (max_order as usize) > MAX_HP_ORDER {
            return Err(format!(
                "ho_geom max_order {max_order} exceeds {MAX_HP_ORDER}"
            ));
        }
        let mut ho = HighOrderGeom::<D> {
            max_order,
            ..Default::default()
        };

        let n_he = r.varint_usize()?;
        if n_he > max_decomp_bytes(r.remaining()) {
            return Err("implausible ho edge_nodes count".into());
        }
        if n_he > 0 {
            let conn = get_conn(&mut r, &vec![2; n_he], np)?;
            let orders: Vec<u8> = get_runs(&mut r, n_he)?
                .into_iter()
                .map(|v| {
                    let o = u8::try_from(v).map_err(|_| "ho edge order out of range")?;
                    if !(2..=MAX_HP_ORDER as u8).contains(&o) {
                        return Err(format!("invalid ho edge order {o}"));
                    }
                    Ok(o)
                })
                .collect::<Result<_, _>>()?;
            let counts: Vec<usize> = orders
                .iter()
                .map(|&o| edge_interior_node_count(o as usize))
                .collect();
            let total_pts = counts
                .iter()
                .try_fold(0usize, |acc, &c| acc.checked_add(c))
                .ok_or("ho edge total point count overflow")?;
            if total_pts > max_decomp_bytes(r.remaining()) / (D * 8).max(1) {
                return Err("implausible ho edge total point count".into());
            }
            let axes: Vec<Vec<f64>> = (0..D)
                .map(|_| get_f64s(&mut r, total_pts))
                .collect::<Result<_, _>>()?;
            let mut off = 0usize;
            ho.edge_nodes.reserve(n_he);
            for i in 0..n_he {
                let a = conn[2 * i];
                let b = conn[2 * i + 1];
                let cnt = counts[i];
                let pts: Vec<[f64; D]> = (off..off + cnt)
                    .map(|idx| std::array::from_fn(|k| axes[k][idx]))
                    .collect();
                off += cnt;
                ho.edge_nodes.push(([a.min(b), a.max(b)], orders[i], pts));
            }
        }

        let n_ht = r.varint_usize()?;
        if n_ht > max_decomp_bytes(r.remaining()) {
            return Err("implausible ho tri_face_nodes count".into());
        }
        if n_ht > 0 {
            let conn = get_conn(&mut r, &vec![3; n_ht], np)?;
            let orders: Vec<u8> = get_runs(&mut r, n_ht)?
                .into_iter()
                .map(|v| {
                    let o = u8::try_from(v).map_err(|_| "ho tri face order out of range")?;
                    if !(3..=MAX_HP_ORDER as u8).contains(&o) {
                        return Err(format!("invalid ho tri face order {o}"));
                    }
                    Ok(o)
                })
                .collect::<Result<_, _>>()?;
            let counts: Vec<usize> = orders
                .iter()
                .map(|&o| tri_face_interior_node_count(o as usize))
                .collect();
            let total_pts = counts
                .iter()
                .try_fold(0usize, |acc, &c| acc.checked_add(c))
                .ok_or("ho tri face total point count overflow")?;
            if total_pts > max_decomp_bytes(r.remaining()) / (D * 8).max(1) {
                return Err("implausible ho tri face total point count".into());
            }
            let axes: Vec<Vec<f64>> = (0..D)
                .map(|_| get_f64s(&mut r, total_pts))
                .collect::<Result<_, _>>()?;
            let mut off = 0usize;
            ho.tri_face_nodes.reserve(n_ht);
            for i in 0..n_ht {
                let key = sorted_tri_key([conn[3 * i], conn[3 * i + 1], conn[3 * i + 2]]);
                let cnt = counts[i];
                let pts: Vec<[f64; D]> = (off..off + cnt)
                    .map(|idx| std::array::from_fn(|k| axes[k][idx]))
                    .collect();
                off += cnt;
                ho.tri_face_nodes.push((key, orders[i], pts));
            }
        }

        let n_hq = r.varint_usize()?;
        if n_hq > max_decomp_bytes(r.remaining()) {
            return Err("implausible ho quad_face_nodes count".into());
        }
        if n_hq > 0 {
            let conn = get_conn(&mut r, &vec![4; n_hq], np)?;
            let orders: Vec<u8> = get_runs(&mut r, n_hq)?
                .into_iter()
                .map(|v| {
                    let o = u8::try_from(v).map_err(|_| "ho quad face order out of range")?;
                    if !(2..=MAX_HP_ORDER as u8).contains(&o) {
                        return Err(format!("invalid ho quad face order {o}"));
                    }
                    Ok(o)
                })
                .collect::<Result<_, _>>()?;
            let counts: Vec<usize> = orders
                .iter()
                .map(|&o| quad_face_interior_node_count(o as usize))
                .collect();
            let total_pts = counts
                .iter()
                .try_fold(0usize, |acc, &c| acc.checked_add(c))
                .ok_or("ho quad face total point count overflow")?;
            if total_pts > max_decomp_bytes(r.remaining()) / (D * 8).max(1) {
                return Err("implausible ho quad face total point count".into());
            }
            let axes: Vec<Vec<f64>> = (0..D)
                .map(|_| get_f64s(&mut r, total_pts))
                .collect::<Result<_, _>>()?;
            let mut off = 0usize;
            ho.quad_face_nodes.reserve(n_hq);
            for i in 0..n_hq {
                let key = crate::mesh::cells::canonical_quad_face([
                    conn[4 * i],
                    conn[4 * i + 1],
                    conn[4 * i + 2],
                    conn[4 * i + 3],
                ]);
                let cnt = counts[i];
                let pts: Vec<[f64; D]> = (off..off + cnt)
                    .map(|idx| std::array::from_fn(|k| axes[k][idx]))
                    .collect();
                off += cnt;
                ho.quad_face_nodes.push((key, orders[i], pts));
            }
        }

        let n_hc = r.varint_usize()?;
        if n_hc > nc {
            return Err("ho cell_nodes count exceeds n_cells".into());
        }
        if n_hc > 0 {
            let cids: Vec<u32> = get_runs(&mut r, n_hc)?
                .into_iter()
                .map(|v| {
                    let cid = u32::try_from(v).map_err(|_| "ho cell id out of range")?;
                    if (cid as usize) >= nc {
                        return Err(format!("ho cell id {cid} out of range (n_cells = {nc})"));
                    }
                    Ok(cid)
                })
                .collect::<Result<_, _>>()?;
            let orders: Vec<u8> = get_runs(&mut r, n_hc)?
                .into_iter()
                .map(|v| {
                    let o = u8::try_from(v).map_err(|_| "ho cell order out of range")?;
                    if o == 0 || (o as usize) > MAX_HP_ORDER {
                        return Err(format!("invalid ho cell order {o}"));
                    }
                    Ok(o)
                })
                .collect::<Result<_, _>>()?;
            let mut counts = Vec::with_capacity(n_hc);
            let mut total_pts = 0usize;
            for i in 0..n_hc {
                let ct = m.types[cids[i] as usize];
                let cnt = cell_interior_node_count(ct, orders[i] as usize);
                if cnt == 0 {
                    return Err(format!(
                        "ho cell {} ({ct:?}) order {} has zero interior nodes",
                        cids[i], orders[i]
                    ));
                }
                total_pts = total_pts
                    .checked_add(cnt)
                    .ok_or("ho cell total point count overflow")?;
                counts.push(cnt);
            }
            if total_pts > max_decomp_bytes(r.remaining()) / (D * 8).max(1) {
                return Err("implausible ho cell total point count".into());
            }
            let axes: Vec<Vec<f64>> = (0..D)
                .map(|_| get_f64s(&mut r, total_pts))
                .collect::<Result<_, _>>()?;
            let mut off = 0usize;
            ho.cell_nodes.reserve(n_hc);
            for i in 0..n_hc {
                let cnt = counts[i];
                let pts: Vec<[f64; D]> = (off..off + cnt)
                    .map(|idx| std::array::from_fn(|k| axes[k][idx]))
                    .collect();
                off += cnt;
                ho.cell_nodes.push((cids[i], orders[i], pts));
            }
        }

        ho.canonicalize();
        if !ho.is_empty() {
            m.ho_geom = Some(ho);
        }
    }
    let mut steps = Vec::with_capacity(ns.min(SAFE_PREALLOC_CAP));
    for _ in 0..ns {
        let value = f64::from_bits(u64::from_le_bytes(r.bytes(8)?.try_into().unwrap()));
        let nfld = r.varint_usize()?;
        if nfld > r.remaining() / 6 {
            return Err("implausible field count in step".into());
        }
        let mut fields = Vec::with_capacity(nfld.min(SAFE_PREALLOC_CAP));
        for _ in 0..nfld {
            let nl = r.varint_usize()?;
            let name =
                String::from_utf8(r.bytes(nl)?.to_vec()).map_err(|_| "field name is not UTF-8")?;
            let location = match r.byte()? {
                0 => Location::Point,
                1 => Location::Cell,
                _ => return Err("bad field location".into()),
            };
            let components = r.byte()? as usize;
            if components == 0 {
                return Err("field components must be non-zero".into());
            }
            let count = if location == Location::Point { np } else { nc };
            let total_vals = count
                .checked_mul(components)
                .ok_or("field element count overflow")?;
            let data = get_f64s(&mut r, total_vals)?;
            fields.push(Field {
                name,
                location,
                components,
                data,
            });
        }
        steps.push(Step { value, fields });
    }
    if r.i != body.len() {
        return Err("trailing bytes".into());
    }
    Ok(Dataset { mesh: m, steps })
}

/// Write a mesh to a file.
pub fn save<const D: usize>(path: &std::path::Path, m: &CellMesh<D>) -> std::io::Result<()> {
    std::fs::write(path, encode(m))
}

/// Write a mesh with result steps to a file.
pub fn save_steps<const D: usize>(
    path: &std::path::Path,
    m: &CellMesh<D>,
    steps: &[Step],
) -> std::io::Result<()> {
    std::fs::write(path, encode_steps(m, steps))
}

/// Read a mesh from a file.
pub fn load<const D: usize>(path: &std::path::Path) -> Result<CellMesh<D>, String> {
    decode(&std::fs::read(path).map_err(|e| e.to_string())?)
}

/// Read a mesh and its result steps from a file.
pub fn load_dataset<const D: usize>(path: &std::path::Path) -> Result<Dataset<D>, String> {
    decode_dataset(&std::fs::read(path).map_err(|e| e.to_string())?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::fixtures::{box_tet, box_tri};

    fn same<const D: usize>(a: &CellMesh<D>, b: &CellMesh<D>) {
        assert_eq!(a.points.len(), b.points.len());
        for (p, q) in a.points.iter().zip(&b.points) {
            for k in 0..D {
                assert_eq!(p[k].to_bits(), q[k].to_bits());
            }
        }
        assert_eq!(a.types, b.types);
        assert_eq!(a.conn, b.conn);
        assert_eq!(a.offsets, b.offsets);
        assert_eq!(a.label, b.label);
        assert_eq!(a.facet_conn, b.facet_conn);
        assert_eq!(a.facet_offsets, b.facet_offsets);
        assert_eq!(a.facet_label, b.facet_label);
    }

    #[test]
    fn varint_and_zigzag_roundtrip() {
        for v in [
            0i64,
            1,
            -1,
            63,
            -64,
            1 << 40,
            -(1 << 40),
            i64::MAX,
            i64::MIN,
        ] {
            assert_eq!(unzigzag(zigzag(v)), v);
            let mut o = Vec::new();
            put_varint(&mut o, zigzag(v));
            assert_eq!(unzigzag(Reader { b: &o, i: 0 }.varint().unwrap()), v);
        }
    }

    #[test]
    fn crc_known_value() {
        assert_eq!(crc32(b"123456789"), 0xCBF4_3926);
    }

    #[test]
    fn roundtrip_2d_3d_and_mixed() {
        let a = CellMesh::from_simplex(&box_tri([[0.0, 1.0], [-2.0, 3.5]], 17, 9));
        same(&a, &decode::<2>(&encode(&a)).unwrap());
        let b = CellMesh::from_simplex(&box_tet([[0.0, 1.0], [0.0, 2.0], [0.0, 3.0]], [4, 3, 2]));
        same(&b, &decode::<3>(&encode(&b)).unwrap());
        let mut c = CellMesh::<3>::new();
        c.points = vec![
            [0.1, 0.2, 0.3],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [2.0, 0.0, 0.0],
            [2.0, 0.0, 1.0],
        ];
        c.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], -4);
        c.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 12);
        c.push_facet(&[0, 1, 2, 3], 5);
        c.push_facet(&[1, 8, 2], 6);
        same(&c, &decode::<3>(&encode(&c)).unwrap());
    }

    #[test]
    fn special_floats_survive() {
        let mut m = CellMesh::<2>::new();
        m.points = vec![
            [0.0, -0.0],
            [f64::MIN_POSITIVE, 1e300],
            [f64::INFINITY, f64::NAN],
            [0.1, 0.1],
        ];
        m.push_cell(CellType::Tri, &[0, 1, 3], 1);
        same(&m, &decode::<2>(&encode(&m)).unwrap());
    }

    #[test]
    fn detects_corruption_truncation_and_wrong_dimension() {
        let a = CellMesh::from_simplex(&box_tri([[0.0, 1.0], [0.0, 1.0]], 5, 5));
        let e = encode(&a);
        let mut bad = e.clone();
        bad[20] ^= 0x40;
        assert!(decode::<2>(&bad).is_err());
        assert!(decode::<2>(&e[..e.len() - 7]).is_err());
        assert!(decode::<3>(&e).is_err());
    }

    fn with_crc(mut body: Vec<u8>) -> Vec<u8> {
        let crc = crc32(&body);
        body.extend_from_slice(&crc.to_le_bytes());
        body
    }

    #[test]
    fn rejects_malicious_huge_counts_and_overflows_without_panic_or_oom() {
        // 1. Reader::bytes overflow (`self.i + usize::MAX`)
        let mut rd = Reader {
            b: &[1, 2, 3],
            i: 2,
        };
        assert!(rd.bytes(usize::MAX).is_err());

        // 2. Overlong / overflowing 10-byte LEB128 varint (`0xFF * 9, 0x7F`)
        let mut bad_vi = vec![0xFFu8; 9];
        bad_vi.push(0x7F);
        assert!(Reader { b: &bad_vi, i: 0 }.varint().is_err());

        // 3. Valid CRC header claiming `n_points = u64::MAX` / `1_000_000_000`
        for &(np, nc, nf, ns) in &[
            (u64::MAX, 1u64, 0u64, 0u64),
            (1_000_000_000, 1, 0, 0),
            (3, 1_000_000_000, 0, 0),
            (3, 1, 1_000_000_000, 0),
            (3, 1, 0, 1_000_000_000),
        ] {
            let mut pkt = Vec::new();
            pkt.extend_from_slice(MAGIC);
            pkt.push(VERSION_V2);
            pkt.push(2);
            put_varint(&mut pkt, np);
            put_varint(&mut pkt, nc);
            put_varint(&mut pkt, nf);
            put_varint(&mut pkt, ns);
            let framed = with_crc(pkt);
            assert!(decode_dataset::<2>(&framed).is_err());
        }

        // 4. Valid CRC header with small `np = 1`, `nc = 0`, `nf = 0`, `ns = 0`, but coordinate
        //    block claiming huge `raw_len` (tag 0 raw and tag 1 compressed)
        for tag in [0u8, 1u8] {
            let mut pkt = Vec::new();
            pkt.extend_from_slice(MAGIC);
            pkt.push(VERSION_V2);
            pkt.push(2);
            put_varint(&mut pkt, 1); // np
            put_varint(&mut pkt, 0); // nc
            put_varint(&mut pkt, 0); // nf
            put_varint(&mut pkt, 0); // ns
            pkt.push(1); // f64 Gorilla XOR flag
            pkt.push(tag);
            put_varint(&mut pkt, (1u64 << 40) + 7); // huge raw_len
            if tag == 1 {
                put_varint(&mut pkt, 2); // tiny comp_len
                pkt.extend_from_slice(&[0, 0]);
            }
            let framed = with_crc(pkt);
            assert!(decode_dataset::<2>(&framed).is_err());
        }

        // 5. Negative facet size (`-1`) in `fsizes` and negative connectivity delta (`-5`)
        {
            let mut pkt = Vec::new();
            pkt.extend_from_slice(MAGIC);
            pkt.push(VERSION_V2);
            pkt.push(2);
            put_varint(&mut pkt, 3); // np
            put_varint(&mut pkt, 1); // nc
            put_varint(&mut pkt, 1); // nf
            put_varint(&mut pkt, 0); // ns
            for _ in 0..2 {
                put_f64s(&mut pkt, &[0.0, 1.0, 0.0]);
            }
            put_runs(&mut pkt, [0i64].into_iter()); // Tri
            put_conn(&mut pkt, &[0, 1, 2], &[0, 3]);
            put_runs(&mut pkt, [1i64].into_iter());
            // Malicious negative facet node count `-1`
            put_runs(&mut pkt, [-1i64].into_iter());
            put_block(&mut pkt, &[0]);
            put_runs(&mut pkt, [1i64].into_iter());
            let framed = with_crc(pkt);
            assert!(decode_dataset::<2>(&framed).is_err());
        }

        // 6. Step with huge `nfld` or `nl` string length overflow
        {
            let mut m = CellMesh::<2>::new();
            m.points = vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
            m.push_cell(CellType::Tri, &[0, 1, 2], 1);
            let mut raw = encode(&m);
            // Strip CRC and rewrite `ns = 0` -> `ns = 1` with huge `nfld`
            raw.truncate(raw.len() - 4);
            // Replace header's `ns = 0` (byte at index 9: MAGIC(4)+VER(1)+D(1)+np(1)+nc(1)+nf(1)=9)
            raw[9] = 1;
            raw.extend_from_slice(&0.0f64.to_bits().to_le_bytes());
            put_varint(&mut raw, 1_000_000); // nfld = 1M in 0 remaining bytes
            let framed = with_crc(raw);
            assert!(decode_dataset::<2>(&framed).is_err());
        }
    }

    fn lcg(seed: &mut u64) -> u64 {
        *seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *seed >> 11
    }

    #[test]
    fn structured_meshes_compress_well() {
        let m = box_tri([[0.0, 1.0], [0.0, 1.0]], 100, 100);
        let a = CellMesh::from_simplex(&m);
        let enc = encode(&a);
        // plain binary arrays: 8 bytes per coordinate + 4 per index + 4 per label
        let plain = a.n_points() * 16
            + a.conn.len() * 4
            + a.n_cells() * 4
            + a.facet_conn.len() * 4
            + a.n_facets() * 4;
        println!("fmsh {} B, plain binary {} B", enc.len(), plain);
        assert!(enc.len() * 8 < plain);
    }

    #[test]
    fn random_data_never_expands_noticeably() {
        let mut s = 11u64;
        let mut m = CellMesh::<3>::new();
        for _ in 0..4000 {
            m.points.push(std::array::from_fn(|_| {
                f64::from_bits(0x3FF0_0000_0000_0000 | (lcg(&mut s) & 0xF_FFFF_FFFF_FFFF))
            }));
        }
        let plain = m.points.len() * 24;
        assert!(
            encode(&m).len() < plain + plain / 100 + 64,
            "{} vs {plain}",
            encode(&m).len()
        );
    }

    #[test]
    fn results_roundtrip_bit_exact() {
        let m = CellMesh::from_simplex(&box_tri([[0.0, 1.0], [0.0, 1.0]], 12, 10));
        let mut s = 5u64;
        let rnd = |s: &mut u64, n: usize| {
            (0..n)
                .map(|_| f64::from_bits(lcg(s) << 11 | (lcg(s) & 0x7FF)))
                .collect::<Vec<_>>()
        };
        let mut special = vec![
            0.0,
            -0.0,
            f64::NAN,
            f64::INFINITY,
            f64::MIN_POSITIVE,
            1.0 / 3.0,
        ];
        special.resize(m.n_points(), 2.5);
        let steps = vec![
            Step {
                value: 0.25,
                fields: vec![
                    Field {
                        name: "u".into(),
                        location: Location::Point,
                        components: 2,
                        data: rnd(&mut s, 2 * m.n_points()),
                    },
                    Field::scalar_on_cells(
                        "area",
                        (0..m.n_cells()).map(|c| m.measure(c)).collect(),
                    ),
                    Field::scalar_on_points("special", special),
                ],
            },
            Step {
                value: 0.5,
                fields: vec![Field::scalar_on_points("const", vec![1.0; m.n_points()])],
            },
        ];
        let enc = encode_steps(&m, &steps);
        let d = decode_dataset::<2>(&enc).unwrap();
        same(&m, &d.mesh);
        assert_eq!(d.steps.len(), 2);
        for (a, b) in steps.iter().zip(&d.steps) {
            assert_eq!(a.value.to_bits(), b.value.to_bits());
            assert_eq!(a.fields.len(), b.fields.len());
            for (f, g) in a.fields.iter().zip(&b.fields) {
                assert_eq!(
                    (&f.name, f.location, f.components),
                    (&g.name, g.location, g.components)
                );
                assert!(
                    f.data
                        .iter()
                        .zip(&g.data)
                        .all(|(x, y)| x.to_bits() == y.to_bits()),
                    "{}",
                    f.name
                );
            }
        }
        // a constant field costs next to nothing
        let with = encode_steps(&m, &steps[1..]).len();
        assert!(with < encode(&m).len() + 80, "{with}");
        // the plain decoder ignores results
        same(&m, &decode::<2>(&enc).unwrap());
    }

    #[test]
    fn smooth_fields_compress_but_stay_exact() {
        let m = CellMesh::from_simplex(&box_tri([[0.0, 1.0], [0.0, 1.0]], 40, 40));
        let u: Vec<f64> = m.points.iter().map(|p| (3.0 * p[0]).sin() * p[1]).collect();
        let enc = encode_steps(
            &m,
            &[Step {
                value: 0.0,
                fields: vec![Field::scalar_on_points("u", u.clone())],
            }],
        );
        let d = decode_dataset::<2>(&enc).unwrap();
        assert!(u
            .iter()
            .zip(&d.steps[0].fields[0].data)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        assert!(enc.len() < encode(&m).len() + u.len() * 8);
    }

    #[test]
    fn fmsh_v3_roundtrips_curved_edge_qp_and_quad_face_nodes_losslessly() {
        let mut m = CellMesh::<3>::new();
        m.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        m.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        m.set_edge_nodes([([0, 1], [0.5, -0.05, 0.0]), ([2, 3], [0.25, 1.02, 0.0])]);
        m.qp_edges = vec![[0, 1]];
        m.set_quad_face_nodes([([0, 1, 2, 3], [0.5, 0.5, -0.02])]);

        let bytes = encode(&m);
        assert_eq!(bytes[4], 3, "curved/QP CellMesh must write .fmsh v3");
        let back = decode::<3>(&bytes).unwrap();
        same(&m, &back);
        assert_eq!(back.edge_nodes, m.edge_nodes);
        assert_eq!(back.qp_edges, m.qp_edges);
        assert_eq!(back.quad_face_nodes, m.quad_face_nodes);
    }

    #[test]
    fn fmsh_v4_roundtrips_ho_geom_losslessly_and_rejects_malicious_counts() {
        use crate::hp::geom::{
            cell_interior_ref_nodes, edge_interior_nodes_01, quad_face_interior_nodes_01,
            tri_face_interior_bary,
        };
        let mut m = CellMesh::<3>::new();
        m.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        m.push_cell(CellType::Prism, &[0, 1, 2, 3, 4, 5], 1);
        m.push_facet(&[0, 2, 1], 1);

        let te = edge_interior_nodes_01(4);
        let e_pts: Vec<[f64; 3]> = te
            .iter()
            .map(|&t| [t, 0.02 * t * (1.0 - t), -0.01 * t * (1.0 - t)])
            .collect();
        let tb = tri_face_interior_bary(4);
        let t_pts: Vec<[f64; 3]> = tb
            .iter()
            .map(|&l| [l[1], l[2], -0.03 * l[0] * l[1] * l[2]])
            .collect();
        let quv = quad_face_interior_nodes_01(3);
        let q_pts: Vec<[f64; 3]> = quv.iter().map(|&[u, v]| [u, 0.01 * u * v, v]).collect();
        let c_pts: Vec<[f64; 3]> = cell_interior_ref_nodes(CellType::Prism, 3)
            .into_iter()
            .map(|[x, y, z]| [x + 0.01 * x * y, y, z])
            .collect();

        let mut ho = HighOrderGeom::<3>::default();
        ho.edge_nodes.push(([1, 0], 4, e_pts)); // unsorted input verifies canonicalization
        ho.tri_face_nodes.push(([2, 0, 1], 4, t_pts));
        ho.quad_face_nodes.push(([0, 1, 4, 3], 3, q_pts));
        ho.cell_nodes.push((0, 3, c_pts));
        m.set_ho_geom(ho);

        // Also include legacy v3 metadata to verify v4 preserves both losslessly.
        m.set_edge_nodes([([0, 3], [0.01, 0.0, 0.5])]);
        m.qp_edges = vec![[0, 3]];

        let bytes = encode(&m);
        assert_eq!(bytes[4], 4, "ho_geom CellMesh must write .fmsh v4");
        let back = decode::<3>(&bytes).unwrap();
        same(&m, &back);
        assert_eq!(back.edge_nodes, m.edge_nodes);
        assert_eq!(back.qp_edges, m.qp_edges);
        assert_eq!(back.ho_geom, m.ho_geom);
        assert_eq!(encode(&back), bytes, "fmsh v4 encode must be deterministic");

        // Malicious v4 packet claiming enormous ho edge count is rejected without OOM/panic.
        let mut pkt = Vec::new();
        pkt.extend_from_slice(MAGIC);
        pkt.push(VERSION_V4);
        pkt.push(3);
        put_varint(&mut pkt, 4); // np
        put_varint(&mut pkt, 1); // nc
        put_varint(&mut pkt, 0); // nf
        put_varint(&mut pkt, 0); // ns
        for _ in 0..3 {
            put_f64s(&mut pkt, &[0.0, 1.0, 0.0, 0.0]);
        }
        put_runs(&mut pkt, [CellType::Tet.code() as i64].into_iter());
        put_conn(&mut pkt, &[0, 1, 2, 3], &[0, 4]);
        put_runs(&mut pkt, [1i64].into_iter());
        put_runs(&mut pkt, std::iter::empty::<i64>());
        put_conn(&mut pkt, &[], &[0]);
        put_runs(&mut pkt, std::iter::empty::<i64>());
        // v3 empty
        put_varint(&mut pkt, 0);
        put_varint(&mut pkt, 0);
        put_varint(&mut pkt, 0);
        // v4 malicious
        pkt.push(4);
        put_varint(&mut pkt, 1_000_000_000);
        let framed = with_crc(pkt);
        assert!(decode_dataset::<3>(&framed).is_err());

        // Straight / empty-Some ho_geom must still emit v2.
        let mut straight = CellMesh::<2>::new();
        straight.points = vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
        straight.push_cell(CellType::Tri, &[0, 1, 2], 1);
        straight.ho_geom = Some(HighOrderGeom::default());
        assert_eq!(encode(&straight)[4], 2);
    }
}
