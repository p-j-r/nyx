mod api;
mod benchmarks;
mod examples;
mod materials;
mod sanitize;
mod tokens;

use std::env;
use std::path::PathBuf;
use std::process;

struct CliArgs {
    repo: PathBuf,
    out: Option<PathBuf>,
    check: bool,
}

fn parse_args() -> Result<CliArgs, String> {
    let mut repo = PathBuf::from(".");
    let mut out = None;
    let mut check = false;

    let mut args = env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--repo" => {
                let val = args
                    .next()
                    .ok_or_else(|| "--repo requires a path argument".to_string())?;
                repo = PathBuf::from(val);
            }
            "--out" => {
                let val = args
                    .next()
                    .ok_or_else(|| "--out requires a path argument".to_string())?;
                out = Some(PathBuf::from(val));
            }
            "--check" => {
                check = true;
            }
            "-h" | "--help" => {
                println!(
                    "Usage: site-prep [--repo <path>] [--out <website_path>] [--check]\n\n\
                     Generates website/sass/_tokens.scss and website/data/*.json from repository\n\
                     sources, enforcing the public confidentiality deny-list."
                );
                process::exit(0);
            }
            other => {
                return Err(format!("unknown argument '{other}' (use --help)"));
            }
        }
    }

    Ok(CliArgs { repo, out, check })
}

fn run() -> Result<(), String> {
    let args = parse_args()?;
    let out_site = args.out.unwrap_or_else(|| args.repo.join("website"));

    let role_count = tokens::generate_tokens_scss(&args.repo, &out_site)?;
    let mat_count = materials::generate_materials_json(&args.repo, &out_site)?;
    let ex_count = examples::generate_examples_json(&args.repo, &out_site)?;
    let (suite_count, target_count) = benchmarks::generate_benchmarks_json(&args.repo, &out_site)?;
    let (cmd_count, catalog_hash) = api::generate_api_json(&args.repo, &out_site)?;

    // Always scan generated output files; when --check is passed, also scan all authored
    // site files under `out_site` (excluding `public` and `target`).
    let scanned = if args.check {
        validate_website_config(&args.repo, &out_site, mat_count, cmd_count, &catalog_hash)?;
        sanitize::scan_website_tree(&out_site)?
    } else {
        let mut total = sanitize::scan_website_tree(&out_site.join("data"))?;
        total += sanitize::scan_website_tree(&out_site.join("sass"))?;
        total
    };

    println!(
        "site-prep: ok | roles={role_count}, materials={mat_count}, examples={ex_count}, \
         benchmark_suites={suite_count} (targets={target_count}), commands={cmd_count} \
         ({catalog_hash}), scanned_files={scanned}, path_leaks=0"
    );
    Ok(())
}

fn validate_website_config(
    repo: &std::path::Path,
    out_site: &std::path::Path,
    mat_count: usize,
    cmd_count: usize,
    catalog_hash: &str,
) -> Result<(), String> {
    let cargo_raw = std::fs::read_to_string(repo.join("Cargo.toml"))
        .map_err(|e| format!("failed to read Cargo.toml: {e}"))?;
    let cargo_toml: toml::Value = cargo_raw
        .parse()
        .map_err(|e| format!("failed to parse Cargo.toml: {e}"))?;
    let ws_version = cargo_toml
        .get("workspace")
        .and_then(|w| w.get("package"))
        .and_then(|p| p.get("version"))
        .and_then(toml::Value::as_str)
        .ok_or_else(|| "missing [workspace.package].version in Cargo.toml".to_string())?;
    let crate_count = cargo_toml
        .get("workspace")
        .and_then(|w| w.get("members"))
        .and_then(toml::Value::as_array)
        .map(Vec::len)
        .ok_or_else(|| "missing [workspace].members in Cargo.toml".to_string())?;

    let cfg_path = out_site.join("config.toml");
    let cfg_raw = std::fs::read_to_string(&cfg_path)
        .map_err(|e| format!("failed to read {}: {e}", cfg_path.display()))?;
    let cfg: toml::Value = cfg_raw
        .parse()
        .map_err(|e| format!("failed to parse {}: {e}", cfg_path.display()))?;
    let extra = cfg
        .get("extra")
        .ok_or_else(|| format!("missing [extra] in {}", cfg_path.display()))?;

    let expected_ver = format!("v{ws_version}");
    if let Some(got) = extra.get("version").and_then(toml::Value::as_str) {
        if got != expected_ver {
            return Err(format!(
                "website/config.toml extra.version is '{got}', expected '{expected_ver}'"
            ));
        }
    }
    if let Some(got) = extra.get("command_count").and_then(toml::Value::as_integer) {
        if got != cmd_count as i64 {
            return Err(format!(
                "website/config.toml extra.command_count is {got}, expected {cmd_count}"
            ));
        }
    }
    if let Some(got) = extra.get("catalog_hash").and_then(toml::Value::as_str) {
        if got != catalog_hash {
            return Err(format!(
                "website/config.toml extra.catalog_hash is '{got}', expected '{catalog_hash}'"
            ));
        }
    }
    if let Some(got) = extra.get("material_count").and_then(toml::Value::as_integer) {
        if got != mat_count as i64 {
            return Err(format!(
                "website/config.toml extra.material_count is {got}, expected {mat_count}"
            ));
        }
    }
    if let Some(got) = extra.get("crate_count").and_then(toml::Value::as_integer) {
        if got != crate_count as i64 {
            return Err(format!(
                "website/config.toml extra.crate_count is {got}, expected {crate_count}"
            ));
        }
    }
    Ok(())
}

fn main() {
    if let Err(err) = run() {
        eprintln!("site-prep error: {err}");
        process::exit(1);
    }
}
