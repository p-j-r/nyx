// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! JSON to and from the values of a script (S4). Written by hand: a script value is a `MontyObject`, an engine value is a `serde_json::Value`,
//! and a number keeps its kind (an integer stays an integer, everything else is a float).
//!
//! Both directions traverse iteratively with an explicit heap work-stack and enforce [`ConvertLimits`] on nesting depth, visited nodes (expanding
//! shared DAGs dynamically so exponential blowup is caught at `max_nodes`), and byte footprint.

use monty_types::unstable::{self, MontyGraph, MontyNode, NodeId};
use monty_types::{CallArgs, MontyObject, ObjectRef};
use serde_json::Value;

/// Resource limits enforced while converting between [`MontyObject`] / [`ObjectRef`] and [`serde_json::Value`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ConvertLimits {
    pub max_depth: usize,
    pub max_nodes: usize,
    pub max_bytes: usize,
}

impl Default for ConvertLimits {
    fn default() -> Self {
        Self {
            max_depth: 128,
            max_nodes: 2_000_000,
            max_bytes: 32 << 20,
        }
    }
}

/// Conservative per-node structural byte charge alongside string/key payloads so large scalar-only containers also respect `max_bytes`.
const NODE_OVERHEAD_BYTES: usize = 8;

/// Maximum pre-allocated container capacity so an untrusted length cannot reserve gigabytes before limits trigger.
const MAX_PREALLOC: usize = 4096;

#[inline]
fn charge(
    nodes: &mut usize,
    bytes: &mut usize,
    extra_bytes: usize,
    lim: ConvertLimits,
) -> Result<(), String> {
    *nodes = nodes
        .checked_add(1)
        .ok_or_else(|| format!("value exceeds maximum node count ({})", lim.max_nodes))?;
    if *nodes > lim.max_nodes {
        return Err(format!(
            "value exceeds maximum node count ({})",
            lim.max_nodes
        ));
    }
    *bytes = bytes
        .checked_add(extra_bytes)
        .ok_or_else(|| format!("value exceeds maximum byte size ({} bytes)", lim.max_bytes))?;
    if *bytes > lim.max_bytes {
        return Err(format!(
            "value exceeds maximum byte size ({} bytes)",
            lim.max_bytes
        ));
    }
    Ok(())
}

enum ToFrame<'a> {
    Array {
        slice: &'a [Value],
        idx: usize,
        ids: Vec<NodeId>,
        depth: usize,
    },
    Object {
        iter: serde_json::map::Iter<'a>,
        pairs: Vec<(NodeId, NodeId)>,
        pending_key_id: Option<NodeId>,
        depth: usize,
    },
}

/// JSON to a script value, iteratively enforcing `lim`.
pub fn try_to_object(v: &Value, lim: ConvertLimits) -> Result<MontyObject, String> {
    let mut graph = MontyGraph::new();
    let mut frames: Vec<ToFrame<'_>> = Vec::new();
    let mut nodes = 0usize;
    let mut bytes = 0usize;
    let mut cur: Option<(&Value, usize)> = Some((v, 0));

    loop {
        let mut child_id = if let Some((val, depth)) = cur.take() {
            if depth > lim.max_depth {
                return Err(format!(
                    "value exceeds maximum nesting depth ({})",
                    lim.max_depth
                ));
            }
            match val {
                Value::Null => {
                    charge(&mut nodes, &mut bytes, NODE_OVERHEAD_BYTES, lim)?;
                    graph.push(MontyNode::None)
                }
                Value::Bool(b) => {
                    charge(&mut nodes, &mut bytes, NODE_OVERHEAD_BYTES, lim)?;
                    graph.push(MontyNode::Bool(*b))
                }
                Value::Number(n) => {
                    charge(&mut nodes, &mut bytes, NODE_OVERHEAD_BYTES, lim)?;
                    let node = match n.as_i64() {
                        Some(i) => MontyNode::Int(i),
                        None => MontyNode::Float(n.as_f64().unwrap_or(f64::NAN)),
                    };
                    graph.push(node)
                }
                Value::String(s) => {
                    charge(
                        &mut nodes,
                        &mut bytes,
                        NODE_OVERHEAD_BYTES.saturating_add(s.len()),
                        lim,
                    )?;
                    graph.push(MontyNode::String(s.clone()))
                }
                Value::Array(a) => {
                    charge(&mut nodes, &mut bytes, NODE_OVERHEAD_BYTES, lim)?;
                    if a.is_empty() {
                        graph.push(MontyNode::List(Vec::new()))
                    } else {
                        if a.len() > lim.max_nodes - nodes {
                            return Err(format!(
                                "value exceeds maximum node count ({})",
                                lim.max_nodes
                            ));
                        }
                        if depth + 1 > lim.max_depth {
                            return Err(format!(
                                "value exceeds maximum nesting depth ({})",
                                lim.max_depth
                            ));
                        }
                        frames.push(ToFrame::Array {
                            slice: a.as_slice(),
                            idx: 1,
                            ids: Vec::with_capacity(a.len().min(MAX_PREALLOC)),
                            depth,
                        });
                        cur = Some((&a[0], depth + 1));
                        continue;
                    }
                }
                Value::Object(o) => {
                    charge(&mut nodes, &mut bytes, NODE_OVERHEAD_BYTES, lim)?;
                    let mut iter = o.iter();
                    if let Some((k, first_v)) = iter.next() {
                        if o.len() > lim.max_nodes - nodes {
                            return Err(format!(
                                "value exceeds maximum node count ({})",
                                lim.max_nodes
                            ));
                        }
                        if depth + 1 > lim.max_depth {
                            return Err(format!(
                                "value exceeds maximum nesting depth ({})",
                                lim.max_depth
                            ));
                        }
                        charge(
                            &mut nodes,
                            &mut bytes,
                            NODE_OVERHEAD_BYTES.saturating_add(k.len()),
                            lim,
                        )?;
                        let k_id = graph.push(MontyNode::String(k.clone()));
                        frames.push(ToFrame::Object {
                            iter,
                            pairs: Vec::with_capacity(o.len().min(MAX_PREALLOC)),
                            pending_key_id: Some(k_id),
                            depth,
                        });
                        cur = Some((first_v, depth + 1));
                        continue;
                    } else {
                        graph.push(MontyNode::Dict(Vec::new()))
                    }
                }
            }
        } else {
            unreachable!("current item must be set before completion step")
        };

        loop {
            match frames.last_mut() {
                None => {
                    return unstable::object_from_graph(graph, child_id)
                        .map_err(|e| format!("failed to construct script value: {e}"));
                }
                Some(ToFrame::Array {
                    slice,
                    idx,
                    ids,
                    depth,
                }) => {
                    ids.push(child_id);
                    if *idx < slice.len() {
                        let next_v = &slice[*idx];
                        *idx += 1;
                        cur = Some((next_v, *depth + 1));
                        break;
                    }
                    let Some(ToFrame::Array { ids, .. }) = frames.pop() else {
                        unreachable!()
                    };
                    child_id = graph.push(MontyNode::List(ids));
                }
                Some(ToFrame::Object {
                    iter,
                    pairs,
                    pending_key_id,
                    depth,
                }) => {
                    let k_id = pending_key_id
                        .take()
                        .expect("pending_key_id set before value");
                    pairs.push((k_id, child_id));
                    if let Some((next_k, next_v)) = iter.next() {
                        charge(
                            &mut nodes,
                            &mut bytes,
                            NODE_OVERHEAD_BYTES.saturating_add(next_k.len()),
                            lim,
                        )?;
                        *pending_key_id = Some(graph.push(MontyNode::String(next_k.clone())));
                        cur = Some((next_v, *depth + 1));
                        break;
                    }
                    let Some(ToFrame::Object { pairs, .. }) = frames.pop() else {
                        unreachable!()
                    };
                    child_id = graph.push(MontyNode::Dict(pairs));
                }
            }
        }
    }
}

/// JSON to a script value using [`ConvertLimits::default()`].
///
/// Iterative and bounded; panics if the value exceeds [`ConvertLimits::default()`]. Prefer [`try_to_object`] when converting fallibly.
pub fn to_object(v: &Value) -> MontyObject {
    try_to_object(v, ConvertLimits::default())
        .unwrap_or_else(|e| panic!("JSON value exceeds conversion limits: {e}"))
}

enum FromFrame<'a> {
    List {
        ids: &'a [NodeId],
        idx: usize,
        items: Vec<Value>,
        depth: usize,
    },
    Dict {
        pairs: &'a [(NodeId, NodeId)],
        idx: usize,
        map: serde_json::Map<String, Value>,
        pending_key: Option<String>,
        depth: usize,
    },
}

fn dict_key_str<'a>(k: ObjectRef<'a>) -> Result<&'a str, String> {
    k.as_str().ok_or_else(|| {
        format!(
            "a dict key of type {} cannot be sent to the engine (keys are text)",
            k.type_name()
        )
    })
}

fn from_object_acc<'a>(
    root: ObjectRef<'a>,
    start_depth: usize,
    lim: ConvertLimits,
    nodes: &mut usize,
    bytes: &mut usize,
) -> Result<Value, String> {
    let mut frames: Vec<FromFrame<'a>> = Vec::new();
    let mut cur: Option<(ObjectRef<'a>, usize)> = Some((root, start_depth));

    loop {
        let mut val = if let Some((obj, depth)) = cur.take() {
            if depth > lim.max_depth {
                return Err(format!(
                    "script value exceeds maximum nesting depth ({})",
                    lim.max_depth
                ));
            }
            match unstable::node(obj) {
                MontyNode::None => {
                    charge(nodes, bytes, NODE_OVERHEAD_BYTES, lim)?;
                    Value::Null
                }
                MontyNode::Bool(b) => {
                    charge(nodes, bytes, NODE_OVERHEAD_BYTES, lim)?;
                    Value::Bool(*b)
                }
                MontyNode::Int(_) | MontyNode::BigInt(_) => {
                    charge(nodes, bytes, NODE_OVERHEAD_BYTES, lim)?;
                    obj.as_int()
                        .map(Value::from)
                        .ok_or_else(|| "an integer larger than 64 bits cannot be sent to the engine (use a float)".to_string())?
                }
                MontyNode::Float(f) => {
                    charge(nodes, bytes, NODE_OVERHEAD_BYTES, lim)?;
                    serde_json::Number::from_f64(*f)
                        .map(Value::Number)
                        .ok_or_else(|| format!("{f} is not a JSON number"))?
                }
                MontyNode::String(s) => {
                    charge(
                        nodes,
                        bytes,
                        NODE_OVERHEAD_BYTES.saturating_add(s.len()),
                        lim,
                    )?;
                    Value::String(s.clone())
                }
                MontyNode::List(ids) | MontyNode::Tuple(ids) => {
                    charge(nodes, bytes, NODE_OVERHEAD_BYTES, lim)?;
                    if ids.is_empty() {
                        Value::Array(Vec::new())
                    } else {
                        if ids.len() > lim.max_nodes - *nodes {
                            return Err(format!(
                                "value exceeds maximum node count ({})",
                                lim.max_nodes
                            ));
                        }
                        if depth + 1 > lim.max_depth {
                            return Err(format!(
                                "script value exceeds maximum nesting depth ({})",
                                lim.max_depth
                            ));
                        }
                        frames.push(FromFrame::List {
                            ids,
                            idx: 1,
                            items: Vec::with_capacity(ids.len().min(MAX_PREALLOC)),
                            depth,
                        });
                        cur = Some((unstable::child(obj, ids[0]), depth + 1));
                        continue;
                    }
                }
                MontyNode::Dict(pairs) => {
                    charge(nodes, bytes, NODE_OVERHEAD_BYTES, lim)?;
                    if pairs.is_empty() {
                        Value::Object(serde_json::Map::new())
                    } else {
                        if pairs.len() > lim.max_nodes - *nodes {
                            return Err(format!(
                                "value exceeds maximum node count ({})",
                                lim.max_nodes
                            ));
                        }
                        if depth + 1 > lim.max_depth {
                            return Err(format!(
                                "script value exceeds maximum nesting depth ({})",
                                lim.max_depth
                            ));
                        }
                        let (k_id, v_id) = pairs[0];
                        let key = dict_key_str(unstable::child(obj, k_id))?;
                        charge(
                            nodes,
                            bytes,
                            NODE_OVERHEAD_BYTES.saturating_add(key.len()),
                            lim,
                        )?;
                        frames.push(FromFrame::Dict {
                            pairs,
                            idx: 1,
                            map: serde_json::Map::with_capacity(pairs.len().min(MAX_PREALLOC)),
                            pending_key: Some(key.to_owned()),
                            depth,
                        });
                        cur = Some((unstable::child(obj, v_id), depth + 1));
                        continue;
                    }
                }
                _ => {
                    return Err(format!(
                        "a value of type {} cannot be sent to the engine",
                        obj.type_name()
                    ))
                }
            }
        } else {
            unreachable!("current item must be set before completion step")
        };

        loop {
            match frames.last_mut() {
                None => return Ok(val),
                Some(FromFrame::List {
                    ids,
                    idx,
                    items,
                    depth,
                }) => {
                    items.push(val);
                    if *idx < ids.len() {
                        let next_id = ids[*idx];
                        *idx += 1;
                        cur = Some((unstable::child(root, next_id), *depth + 1));
                        break;
                    }
                    let Some(FromFrame::List { items, .. }) = frames.pop() else {
                        unreachable!()
                    };
                    val = Value::Array(items);
                }
                Some(FromFrame::Dict {
                    pairs,
                    idx,
                    map,
                    pending_key,
                    depth,
                }) => {
                    let k = pending_key.take().expect("pending_key set before value");
                    map.insert(k, val);
                    if *idx < pairs.len() {
                        let (k_id, v_id) = pairs[*idx];
                        *idx += 1;
                        let key = dict_key_str(unstable::child(root, k_id))?;
                        charge(
                            nodes,
                            bytes,
                            NODE_OVERHEAD_BYTES.saturating_add(key.len()),
                            lim,
                        )?;
                        *pending_key = Some(key.to_owned());
                        cur = Some((unstable::child(root, v_id), *depth + 1));
                        break;
                    }
                    let Some(FromFrame::Dict { map, .. }) = frames.pop() else {
                        unreachable!()
                    };
                    val = Value::Object(map);
                }
            }
        }
    }
}

/// A script value to JSON using [`ConvertLimits::default()`]; a value JSON cannot hold (a function, a set, a dict key that is not text, an integer
/// past 64 bits, or one exceeding the conversion limits) is an error.
pub fn from_object(o: ObjectRef) -> Result<Value, String> {
    from_object_with_limits(o, ConvertLimits::default())
}

/// A script value to JSON, iteratively enforcing `lim` across depth, visited nodes, and byte size.
pub fn from_object_with_limits(o: ObjectRef, lim: ConvertLimits) -> Result<Value, String> {
    let mut nodes = 0usize;
    let mut bytes = 0usize;
    from_object_acc(o, 0, lim, &mut nodes, &mut bytes)
}

/// The arguments of one command call as the engine's JSON object: the keyword arguments, or one positional dict. `skip` leading positional
/// arguments (the command name of `nyx.call`) are not part of it.
pub fn args_json(args: &CallArgs, skip: usize) -> Result<Value, String> {
    let pos_len = args.args().len().saturating_sub(skip);
    let kw_len = args.kwargs().len();
    match (pos_len, kw_len == 0) {
        (0, _) => {
            let lim = ConvertLimits::default();
            let mut nodes = 0usize;
            let mut bytes = 0usize;
            charge(&mut nodes, &mut bytes, NODE_OVERHEAD_BYTES, lim)?;
            let mut m = serde_json::Map::new();
            for (k, x) in args.kwargs() {
                let key = k.as_str().ok_or("a keyword name is not text")?;
                charge(&mut nodes, &mut bytes, NODE_OVERHEAD_BYTES.saturating_add(key.len()), lim)?;
                m.insert(key.to_string(), from_object_acc(x, 1, lim, &mut nodes, &mut bytes)?);
            }
            Ok(Value::Object(m))
        }
        (1, true) => {
            let arg0 = args.args().nth(skip).expect("pos_len == 1");
            if arg0.type_name() == "dict" {
                from_object(arg0)
            } else {
                Err("call a command with keyword arguments (nyx.set_param(name=\"w\", value=5e-7)) or with one dict".to_string())
            }
        }
        _ => Err("call a command with keyword arguments (nyx.set_param(name=\"w\", value=5e-7)) or with one dict".to_string()),
    }
}
