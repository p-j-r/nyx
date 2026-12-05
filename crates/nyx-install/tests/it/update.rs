// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unit and integration tests for `nyx_install::update` (SHA-256, SemVer, SSRF URL validation,
//! `SHA256SUMS.txt` parsing & mismatch exit codes, GitHub Release JSON asset selection, and CLI parsing).

use nyx_install::cli::{parse_args, Action};
use nyx_install::safety::write_private_temp_file;
use nyx_install::tx::exit_code_of;
use nyx_install::update::{
    parse_release_json, parse_sha256sums, sha256_file_hex, sha256_hex, target_triple,
    validate_release_url, verify_zip_sha256, SemVer, Sha256,
};

#[test]
fn sha256_nist_fips_180_4_vectors() {
    assert_eq!(
        sha256_hex(b""),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    assert_eq!(
        sha256_hex(b"abc"),
        "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    assert_eq!(
        sha256_hex(b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"),
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
    );
    assert_eq!(
        sha256_hex(
            b"abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmnoijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu"
        ),
        "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1"
    );

    // Streaming update across varying chunk boundaries matches one-shot digest.
    let msg = b"abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmnoijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu";
    let mut h = Sha256::new();
    for chunk in msg.chunks(7) {
        h.update(chunk);
    }
    assert_eq!(
        h.finalize_hex(),
        "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1"
    );
}

#[test]
fn sha256_file_streams_large_payload() {
    let data = vec![b'a'; 150_000];
    let guard = write_private_temp_file(&std::env::temp_dir(), ".nyx-test-sha-", ".bin", &data)
        .expect("create temp file");
    let expected = sha256_hex(&data);
    let actual = sha256_file_hex(guard.path()).expect("hash file");
    assert_eq!(actual, expected);
}

#[test]
fn semver_parsing_and_ordering() {
    let v030 = SemVer::parse("v0.3.0").unwrap();
    let v031_rc1 = SemVer::parse("0.3.1-rc1").unwrap();
    let v031 = SemVer::parse("0.3.1").unwrap();
    let v040_rc1 = SemVer::parse("v0.4.0-rc1").unwrap();
    let v040_rc2 = SemVer::parse("0.4.0-rc.2").unwrap();
    let v040_rc10 = SemVer::parse("0.4.0-rc.10").unwrap();
    let v040 = SemVer::parse("0.4.0").unwrap();
    let v0100 = SemVer::parse("0.10.0").unwrap();

    assert_eq!(v030.to_string(), "0.3.0");
    assert_eq!(v040_rc1.pre.as_deref(), Some("rc1"));
    assert!(v031 > v031_rc1);
    assert!(v031_rc1 > v030);
    assert!(v040_rc10 > v040_rc2);
    assert!(v040 > v040_rc10);
    assert!(v0100 > v030);
    assert!(v0100 > v040);

    // Build metadata does not affect precedence.
    let with_meta = SemVer::parse("0.3.1+git.deadbeef").unwrap();
    assert_eq!(with_meta, v031);

    for bad in [
        "",
        "v",
        "0.3",
        "0.3.0.1",
        "0.3.-1",
        "0.3.0-",
        "0.3.0+",
        "not-a-ver",
    ] {
        assert!(SemVer::parse(bad).is_err(), "should reject '{bad}'");
    }
}

#[test]
fn parse_sha256sums_formats_and_malformed_lines() {
    let h1 = "BA7816BF8F01CFEA414140DE5DAE2223B00361A396177A9CB410FF61F20015AD";
    let h2 = "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1";
    let h3 = "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855";
    let sums = format!(
        "# release checksums\r\n\
         \r\n\
         not-a-hash  nyx-0.3.1-bad.zip\r\n\
         {h1}a  nyx-0.3.1-too-long.zip\r\n\
         {h1}  nyx-0.3.1-x86_64-pc-windows-msvc.zip\r\n\
         {h2} *nyx-0.3.1-x86_64-unknown-linux-gnu.zip\n\
         {h3}  ./nyx-0.3.1-aarch64-apple-darwin.zip\n\
         {h2} *./nyx-0.3.1-x86_64-apple-darwin.zip\n"
    );

    assert_eq!(
        parse_sha256sums(&sums, "nyx-0.3.1-x86_64-pc-windows-msvc.zip").as_deref(),
        Some("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
    );
    assert_eq!(
        parse_sha256sums(&sums, "nyx-0.3.1-x86_64-unknown-linux-gnu.zip").as_deref(),
        Some(h2)
    );
    assert_eq!(
        parse_sha256sums(&sums, "nyx-0.3.1-aarch64-apple-darwin.zip").as_deref(),
        Some(h3)
    );
    assert_eq!(
        parse_sha256sums(&sums, "nyx-0.3.1-x86_64-apple-darwin.zip").as_deref(),
        Some(h2)
    );
    assert_eq!(parse_sha256sums(&sums, "nyx-0.3.1-missing.zip"), None);
    assert_eq!(parse_sha256sums(&sums, "nyx-0.3.1-bad.zip"), None);
    assert_eq!(parse_sha256sums(&sums, "nyx-0.3.1-too-long.zip"), None);
}

#[test]
fn verify_zip_sha256_detects_mismatch_with_exit_code_5() {
    let payload = b"legit release zip bytes";
    let guard = write_private_temp_file(&std::env::temp_dir(), ".nyx-test-zip-", ".zip", payload)
        .expect("create temp zip");
    let good_hash = sha256_hex(payload);
    let good_sums = format!("{good_hash}  nyx-0.3.1-x86_64-pc-windows-msvc.zip\n");

    let verified = verify_zip_sha256(
        guard.path(),
        &good_sums,
        "nyx-0.3.1-x86_64-pc-windows-msvc.zip",
    )
    .expect("matching digest should succeed");
    assert_eq!(verified, good_hash);

    let wrong_sums =
        "0000000000000000000000000000000000000000000000000000000000000000  nyx-0.3.1-x86_64-pc-windows-msvc.zip\n";
    let err = verify_zip_sha256(
        guard.path(),
        wrong_sums,
        "nyx-0.3.1-x86_64-pc-windows-msvc.zip",
    )
    .expect_err("tampered checksum must fail");
    assert_eq!(exit_code_of(&err), 5);
    assert!(err.to_string().contains("SHA-256"));

    let missing_err = verify_zip_sha256(
        guard.path(),
        &good_sums,
        "nyx-0.3.1-aarch64-apple-darwin.zip",
    )
    .expect_err("missing entry must fail");
    assert_eq!(exit_code_of(&missing_err), 5);
}

#[test]
fn validate_release_url_ssrf_allowlist() {
    for good in [
        "https://api.github.com/repos/p-j-r/nyx/releases/latest",
        "https://github.com/p-j-r/nyx/releases/download/v0.3.1/nyx-0.3.1-x86_64-pc-windows-msvc.zip",
        "https://objects.githubusercontent.com/github-production-release-asset-2e65be/123/asset?sig=abc%2Fdef",
        "https://release-assets.githubusercontent.com/github-production-release-asset/123/nyx.zip?se=2026",
    ] {
        assert_eq!(validate_release_url(good).unwrap(), good);
    }

    for bad in [
        "",
        "http://github.com/p-j-r/nyx/releases/latest",
        "file:///etc/passwd",
        "https://evil.com/nyx.zip",
        "https://github.com.evil.com/nyx.zip",
        "https://user:pass@github.com/p-j-r/nyx",
        "https://github.com@evil.com/nyx.zip",
        "https://github.com:8443/p-j-r/nyx",
        "https://127.0.0.1/repos/p-j-r/nyx",
        "https://[::1]/repos/p-j-r/nyx",
        "https://github.com/p-j-r/nyx/../../evil",
        "https://github.com/p-j-r/nyx/%2e%2e/evil",
        "https://github.com/p-j-r\\nyx",
        "https://github.com/p-j-r/nyx/releases/latest\n--output /tmp/pwn",
        " https://github.com/p-j-r/nyx/releases/latest",
    ] {
        assert!(
            validate_release_url(bad).is_err(),
            "should reject unsafe URL '{bad}'"
        );
    }
}

fn sample_release_json(tag: &str, prerelease: bool, draft: bool) -> String {
    let ver = tag.strip_prefix('v').unwrap_or(tag);
    format!(
        r#"{{
            "tag_name": "{tag}",
            "html_url": "https://github.com/p-j-r/nyx/releases/tag/{tag}",
            "draft": {draft},
            "prerelease": {prerelease},
            "assets": [
                {{
                    "name": "nyx-{ver}-x86_64-pc-windows-msvc.zip",
                    "browser_download_url": "https://github.com/p-j-r/nyx/releases/download/{tag}/nyx-{ver}-x86_64-pc-windows-msvc.zip"
                }},
                {{
                    "name": "nyx-{ver}-x86_64-unknown-linux-gnu.zip",
                    "browser_download_url": "https://github.com/p-j-r/nyx/releases/download/{tag}/nyx-{ver}-x86_64-unknown-linux-gnu.zip"
                }},
                {{
                    "name": "nyx-{ver}-aarch64-apple-darwin.zip",
                    "browser_download_url": "https://github.com/p-j-r/nyx/releases/download/{tag}/nyx-{ver}-aarch64-apple-darwin.zip"
                }},
                {{
                    "name": "nyx-{ver}-x86_64-apple-darwin.zip",
                    "browser_download_url": "https://github.com/p-j-r/nyx/releases/download/{tag}/nyx-{ver}-x86_64-apple-darwin.zip"
                }},
                {{
                    "name": "SHA256SUMS.txt",
                    "browser_download_url": "https://github.com/p-j-r/nyx/releases/download/{tag}/SHA256SUMS.txt"
                }}
            ]
        }}"#
    )
}

#[test]
fn parse_release_json_all_four_platform_triples() {
    let json = sample_release_json("v0.3.1", false, false);
    for triple in [
        "x86_64-pc-windows-msvc",
        "x86_64-unknown-linux-gnu",
        "aarch64-apple-darwin",
        "x86_64-apple-darwin",
    ] {
        let info = parse_release_json(&json, "0.3.0", triple, false).unwrap();
        assert_eq!(info.current, "0.3.0");
        assert_eq!(info.latest, "0.3.1");
        assert!(info.update_available);
        assert!(!info.prerelease);
        assert_eq!(info.asset_name, format!("nyx-0.3.1-{triple}.zip"));
        assert!(info.asset_url.ends_with(&format!("nyx-0.3.1-{triple}.zip")));
        assert!(info
            .checksums_url
            .as_deref()
            .is_some_and(|u| u.ends_with("/SHA256SUMS.txt")));
    }

    // Up-to-date check.
    let same = parse_release_json(&json, "0.3.1", "x86_64-pc-windows-msvc", false).unwrap();
    assert!(!same.update_available);
    let newer_local = parse_release_json(&json, "0.4.0", "x86_64-pc-windows-msvc", false).unwrap();
    assert!(!newer_local.update_available);
}

#[test]
fn parse_release_json_prerelease_and_draft_filtering() {
    let list_json = format!(
        "[{}, {}, {}]",
        sample_release_json("v0.5.0", false, true),
        sample_release_json("v0.4.0-rc1", true, false),
        sample_release_json("v0.3.1", false, false),
    );

    let stable = parse_release_json(&list_json, "0.3.0", "x86_64-unknown-linux-gnu", false)
        .expect("stable selection");
    assert_eq!(stable.latest, "0.3.1");
    assert!(!stable.prerelease);
    assert!(stable.update_available);

    let pre = parse_release_json(&list_json, "0.3.0", "x86_64-unknown-linux-gnu", true)
        .expect("prerelease selection");
    assert_eq!(pre.latest, "0.4.0-rc1");
    assert!(pre.prerelease);
    assert!(pre.update_available);
    assert_eq!(pre.asset_name, "nyx-0.4.0-rc1-x86_64-unknown-linux-gnu.zip");
}

#[test]
fn parse_release_json_rejects_untrusted_asset_host() {
    let hostile = r#"{
        "tag_name": "v0.3.2",
        "html_url": "https://github.com/p-j-r/nyx/releases/tag/v0.3.2",
        "draft": false,
        "prerelease": false,
        "assets": [
            {
                "name": "nyx-0.3.2-x86_64-pc-windows-msvc.zip",
                "browser_download_url": "https://evil.example/nyx-0.3.2-x86_64-pc-windows-msvc.zip"
            }
        ]
    }"#;
    let err = parse_release_json(hostile, "0.3.0", "x86_64-pc-windows-msvc", false)
        .expect_err("must reject hostile asset host");
    assert!(err.to_string().contains("allowlist"));
}

#[test]
fn cli_parses_update_and_check_update_flags() {
    let args = |s: &[&str]| -> Vec<String> { s.iter().map(|v| v.to_string()).collect() };

    let p1 = parse_args(&args(&["check-update", "--json", "--prerelease"])).unwrap();
    assert_eq!(p1.action, Some(Action::CheckUpdate));
    assert!(p1.json);
    assert!(p1.prerelease);
    assert!(!p1.check);

    let p2 = parse_args(&args(&["update", "--check", "--prerelease"])).unwrap();
    assert_eq!(p2.action, Some(Action::Update));
    assert!(p2.check);
    assert!(p2.prerelease);

    let p3 = parse_args(&args(&["update", "--yes", "--quiet"])).unwrap();
    assert_eq!(p3.action, Some(Action::Update));
    assert!(p3.yes);
    assert!(p3.quiet);
    assert!(!p3.check);
}

#[test]
fn host_target_triple_is_supported() {
    let t = target_triple().expect("current host should map to a supported target triple");
    assert!(
        matches!(
            t,
            "x86_64-pc-windows-msvc"
                | "x86_64-unknown-linux-gnu"
                | "aarch64-apple-darwin"
                | "x86_64-apple-darwin"
        ),
        "unexpected triple '{t}'"
    );
}

#[test]
fn cli_offline_check_update_and_help_wiring() {
    let bin = env!("CARGO_BIN_EXE_nyx-setup");

    let help = std::process::Command::new(bin)
        .arg("--help")
        .output()
        .expect("run nyx-setup --help");
    assert!(help.status.success());
    let help_out = String::from_utf8_lossy(&help.stdout);
    for needle in ["update", "check-update", "--check", "--prerelease"] {
        assert!(
            help_out.contains(needle),
            "--help missing '{needle}': {help_out}"
        );
    }

    let offline_check = std::process::Command::new(bin)
        .args(["check-update", "--json"])
        .env("NYX_OFFLINE", "1")
        .output()
        .expect("run nyx-setup check-update --json offline");
    assert!(!offline_check.status.success());
    let stdout = String::from_utf8_lossy(&offline_check.stdout);
    let parsed: serde_json::Value =
        serde_json::from_str(&stdout).expect("offline --json output must be valid JSON");
    assert_eq!(parsed["ok"], serde_json::json!(false));
    assert!(
        parsed["error"]
            .as_str()
            .unwrap_or("")
            .to_ascii_lowercase()
            .contains("offline"),
        "expected offline error, got {parsed}"
    );

    let offline_update_check = std::process::Command::new(bin)
        .args(["update", "--check"])
        .env("NYX_OFFLINE", "true")
        .output()
        .expect("run nyx-setup update --check offline");
    assert!(!offline_update_check.status.success());
    let stderr = String::from_utf8_lossy(&offline_update_check.stderr);
    assert!(
        stderr.to_ascii_lowercase().contains("offline"),
        "expected offline stderr message, got {stderr}"
    );
}
