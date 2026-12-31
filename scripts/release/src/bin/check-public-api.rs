//! Check source compatibility across published and pull-request baselines.

use std::{
    collections::BTreeMap,
    fs,
    path::Path,
    process::{Command, ExitCode},
    sync::LazyLock,
};

use regex::Regex;
use semver::Version;
use serde::Deserialize;
use siderust_release::default_root;

const POLICY_PATH: &str = ".github/public-api.toml";
const SEMVER_CHECKS_VERSION: &str = "cargo-semver-checks 0.52.0";
const FINDINGS_EXIT_CODE: i32 = 100;

const PROFILES: [(&str, &[&str]); 4] = [
    ("default", &["--default-features"]),
    ("all", &["--all-features"]),
    (
        "compact",
        &["--only-explicit-features", "--features", "embedded-compact"],
    ),
    (
        "full-offline",
        &[
            "--only-explicit-features",
            "--features",
            "full-ephemeris,full-nutation",
        ],
    ),
];

#[derive(Deserialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
enum Mode {
    Stabilization,
    Maintenance,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Policy {
    mode: Mode,
    published: String,
    #[serde(default)]
    exceptions: Vec<Exception>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Exception {
    baseline: String,
    findings: String,
    review: String,
    rationale: String,
    migration: String,
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Finding {
    lint: String,
    item: String,
    profile: String,
}

type Findings = BTreeMap<Finding, usize>;

fn read_policy(contents: &str) -> Result<Policy, String> {
    let policy: Policy = toml::from_str(contents).map_err(|error| error.to_string())?;
    Version::parse(&policy.published).map_err(|error| error.to_string())?;
    for entry in &policy.exceptions {
        if entry.baseline != "pr-base" && entry.baseline != published_scope(&policy) {
            return Err(format!("invalid exception baseline: {}", entry.baseline));
        }
        if !entry
            .review
            .starts_with("https://github.com/Siderust/siderust/pull/")
            || entry.rationale.trim().is_empty()
            || entry.migration.trim().is_empty()
        {
            return Err("each exception requires a review, rationale and migration".into());
        }
    }
    Ok(policy)
}

fn published_scope(policy: &Policy) -> String {
    format!("published:{}", policy.published)
}

fn validate_transition(base: Option<&Policy>, candidate: &Policy) -> Result<(), String> {
    if let Some(base) = base {
        let baseline = Version::parse(&base.published).map_err(|error| error.to_string())?;
        let published = Version::parse(&candidate.published).map_err(|error| error.to_string())?;
        if base.mode == Mode::Maintenance && candidate.mode == Mode::Stabilization {
            return Err("maintenance policy cannot revert to stabilization".into());
        }
        if published < baseline || (base.mode != candidate.mode && published == baseline) {
            return Err("the maintenance transition requires a newer published baseline".into());
        }
    }
    Ok(())
}

fn base_exception_policy<'a>(base: Option<&'a Policy>, candidate: &Policy) -> Option<&'a Policy> {
    base.filter(|base| base.mode == Mode::Maintenance && candidate.mode == Mode::Maintenance)
}

fn read_findings(contents: &str) -> Result<Findings, String> {
    let mut findings = Findings::new();
    for line in contents
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
    {
        let mut fields = line.splitn(3, '\t');
        let (Some(profiles), Some(lint), Some(item)) =
            (fields.next(), fields.next(), fields.next())
        else {
            return Err(format!("invalid exception finding: {line}"));
        };
        if lint.is_empty() || item.is_empty() {
            return Err(format!("missing lint or item: {line}"));
        }
        for field in profiles.split(',') {
            let (profile, count) = field
                .split_once('=')
                .ok_or_else(|| format!("invalid profile count: {field}"))?;
            let count = count.parse::<usize>().map_err(|error| error.to_string())?;
            if !PROFILES.iter().any(|(known, _)| *known == profile) || count == 0 {
                return Err(format!("invalid profile count: {field}"));
            }
            let key = Finding {
                lint: lint.into(),
                item: item.into(),
                profile: profile.into(),
            };
            if findings.insert(key, count).is_some() {
                return Err(format!("duplicate exception finding: {line}"));
            }
        }
    }
    if findings.is_empty() {
        return Err("empty exception findings file".into());
    }
    Ok(findings)
}

fn read_exceptions(
    policy: &Policy,
    read: impl Fn(&str) -> Result<String, String>,
) -> Result<BTreeMap<String, Findings>, String> {
    let mut approvals = BTreeMap::<String, Findings>::new();
    for exception in &policy.exceptions {
        // Check the migration guide with the policy revision that registers it.
        read(exception.migration.split('#').next().unwrap())?;
        let contents = read(&exception.findings)?;
        let agreed = approvals.entry(exception.baseline.clone()).or_default();
        for (finding, count) in read_findings(&contents)? {
            if agreed.insert(finding.clone(), count).is_some() {
                return Err(format!("overlapping exception: {finding:?}"));
            }
        }
    }
    Ok(approvals)
}

fn parse_findings(stdout: &str, profile: &str) -> Result<Findings, String> {
    // Drop volatile source roots and line numbers. Keep the Rust file and
    // complete rendered diagnostic, including the public path when reported.
    // The greedy prefix skips registry cache roots containing another /src/.
    static SPAN: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?:[^\s,:]*/)?(src/[^\s,:]+\.rs):[0-9]+(?::[0-9]+)?")
            .expect("valid source-span pattern")
    });
    let mut findings = Findings::new();
    // The pinned CLI has one block per lint followed by its indented results.
    for block in stdout.split("\n--- ") {
        let Some(failure) = block.strip_prefix("failure ") else {
            continue;
        };
        let (lint, _) = failure.split_once(": ").ok_or("missing semver lint ID")?;
        let (_, results) = failure
            .split_once("\nFailed in:\n")
            .ok_or("missing semver finding details")?;
        if results.trim().is_empty() {
            return Err(format!("semver lint {lint} returned no findings"));
        }
        for line in results.lines().filter(|line| !line.trim().is_empty()) {
            let item = line
                .strip_prefix("  ")
                .ok_or("unexpected semver finding format")?;
            let item = SPAN.replace_all(item, "$1").into_owned();
            let key = Finding {
                lint: lint.into(),
                item,
                profile: profile.into(),
            };
            *findings.entry(key).or_default() += 1;
        }
    }
    if findings.is_empty() {
        return Err("semver-checks reported failure without recognizable findings".into());
    }
    Ok(findings)
}

fn exceeds_approval(finding: &Finding, count: usize, allowed: Option<&Findings>) -> bool {
    count
        > allowed
            .and_then(|items| items.get(finding))
            .copied()
            .unwrap_or(0)
}

fn report_findings(findings: &Findings) {
    let mut items = BTreeMap::<_, Vec<_>>::new();
    for (finding, count) in findings {
        items
            .entry((&finding.lint, &finding.item))
            .or_default()
            .push(format!("{}={count}", finding.profile));
    }
    for ((lint, item), profiles) in items {
        // The output can be copied into an exception file for review.
        eprintln!("{}\t{lint}\t{item}", profiles.join(","));
    }
}

fn output(command: &mut Command) -> Result<String, String> {
    let result = command.output().map_err(|error| error.to_string())?;
    if !result.status.success() {
        return Err(format!(
            "{command:?}: {}",
            String::from_utf8_lossy(&result.stderr)
        ));
    }
    String::from_utf8(result.stdout).map_err(|error| error.to_string())
}

fn check_baseline(
    root: &Path,
    label: &str,
    baseline: [&str; 2],
    allowed: Option<&Findings>,
) -> Result<bool, String> {
    let mut findings = Findings::new();
    for (profile, features) in PROFILES {
        println!("Comparing the public API with {label} ({profile})");
        let result = Command::new("cargo")
            .current_dir(root)
            .args([
                "semver-checks",
                "--package",
                "siderust",
                "--color",
                "never",
                "--release-type",
                "minor",
            ])
            .args(baseline)
            .args(features)
            .output()
            .map_err(|error| format!("cargo semver-checks did not start: {error}"))?;
        match result.status.code() {
            Some(0) => {}
            Some(FINDINGS_EXIT_CODE) => {
                let stdout =
                    std::str::from_utf8(&result.stdout).map_err(|error| error.to_string())?;
                findings.extend(parse_findings(stdout, profile)?);
            }
            _ => {
                return Err(format!(
                    "cargo semver-checks failed for {label} ({profile}): {}\n{}\n{}",
                    result.status,
                    String::from_utf8_lossy(&result.stdout),
                    String::from_utf8_lossy(&result.stderr),
                ));
            }
        }
    }
    let count = findings.values().sum::<usize>();
    findings.retain(|finding, count| exceeds_approval(finding, *count, allowed));
    if findings.is_empty() {
        println!("{label}: {count} approved findings");
        Ok(true)
    } else {
        eprintln!("{label}: findings without a scoped approval");
        report_findings(&findings);
        Ok(false)
    }
}

fn run(base: &str) -> Result<ExitCode, String> {
    let root = default_root();
    let policy = read_policy(
        &fs::read_to_string(root.join(POLICY_PATH)).map_err(|error| error.to_string())?,
    )?;
    let git = || {
        let mut command = Command::new("git");
        command.current_dir(&root);
        command
    };
    let revision = output(git().args([
        "rev-parse",
        "--verify",
        "--end-of-options",
        &format!("{base}^{{commit}}"),
    ]))?;
    let revision = revision.trim();
    let read_base = |path: &str| output(git().args(["show", &format!("{revision}:{path}")]));
    let base_policy = if output(git().args(["ls-tree", revision, "--", POLICY_PATH]))?.is_empty() {
        None
    } else {
        Some(read_policy(&read_base(POLICY_PATH)?)?)
    };
    validate_transition(base_policy.as_ref(), &policy)?;
    let candidate_exceptions = read_exceptions(&policy, |path| {
        fs::read_to_string(root.join(path)).map_err(|error| format!("{path}: {error}"))
    })?;
    let approvals = if policy.mode == Mode::Stabilization {
        candidate_exceptions
    } else if let Some(base_policy) = base_exception_policy(base_policy.as_ref(), &policy) {
        read_exceptions(base_policy, read_base)?
    } else {
        BTreeMap::new()
    };

    let version = output(
        Command::new("cargo")
            .current_dir(&root)
            .args(["semver-checks", "--version"]),
    )?;
    if version.trim() != SEMVER_CHECKS_VERSION {
        return Err(format!(
            "expected {SEMVER_CHECKS_VERSION}, found {}",
            version.trim()
        ));
    }

    let published = published_scope(&policy);
    println!("Pull-request base: {revision}");
    let pr_pass = check_baseline(
        &root,
        "pr-base",
        ["--baseline-rev", revision],
        approvals.get("pr-base"),
    )?;
    let published_pass = check_baseline(
        &root,
        &published,
        ["--baseline-version", &policy.published],
        approvals.get(&published),
    )?;
    Ok(if pr_pass && published_pass {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
}

fn main() -> ExitCode {
    let mut args = std::env::args().skip(1);
    let (Some(base), None) = (args.next(), args.next()) else {
        eprintln!("usage: check-public-api <pr-base-revision>");
        return ExitCode::from(2);
    };
    run(&base).unwrap_or_else(|error| {
        eprintln!("{error}");
        ExitCode::from(2)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finding_approvals_are_specific_to_lint_item_and_profile() {
        let approved =
            read_findings("default=1\tfunction_missing\tfunction example::old in src/lib.rs")
                .unwrap();
        let approved_finding = approved.keys().next().unwrap();
        assert!(!exceeds_approval(approved_finding, 1, Some(&approved)));
        assert!(exceeds_approval(approved_finding, 2, Some(&approved)));
        for finding in [
            Finding {
                item: "function example::other in src/lib.rs".into(),
                ..approved_finding.clone()
            },
            Finding {
                lint: "function_parameter_count_changed".into(),
                ..approved_finding.clone()
            },
            Finding {
                profile: "compact".into(),
                ..approved_finding.clone()
            },
        ] {
            assert!(exceeds_approval(&finding, 1, Some(&approved)));
        }
        assert!(exceeds_approval(approved_finding, 1, None));
    }

    #[test]
    fn reports_keep_exact_items_and_source_files() {
        let raw = "\n\n--- failure function_missing: pub fn removed or renamed ---\n\n\
                   Description:\nA function was removed.\n\nFailed in:\n  \
                   function example::old in /tmp/local/project/src/lib.rs:32\n  \
                   function example::other in /home/local/.cargo/registry/src/index.crates.io-abcdef/example-0.1.0/src/submod.rs:71\n\n";
        let findings = parse_findings(raw, "default").unwrap();
        let items: Vec<_> = findings
            .keys()
            .map(|finding| finding.item.as_str())
            .collect();
        assert_eq!(
            items,
            [
                "function example::old in src/lib.rs",
                "function example::other in src/submod.rs"
            ]
        );
        assert!(parse_findings("--- unexpected output ---", "default").is_err());
    }

    #[test]
    fn maintenance_accepts_only_preexisting_maintenance_approvals() {
        let stabilization = read_policy("mode = 'stabilization'\npublished = '0.19.0'").unwrap();
        let base = read_policy("mode = 'maintenance'\npublished = '0.20.0'").unwrap();
        let proposal = read_policy(
            "mode = 'maintenance'\npublished = '0.20.0'\n\
             [[exceptions]]\n\
             baseline = 'pr-base'\n\
             review = 'https://github.com/Siderust/siderust/pull/42'\n\
             rationale = 'Make the contract explicit'\n\
             migration = 'doc/migration.md'\n\
             findings = '.github/public-api-findings.tsv'",
        )
        .unwrap();
        assert_eq!(proposal.exceptions.len(), 1);
        assert!(base_exception_policy(Some(&stabilization), &proposal).is_none());
        assert!(base_exception_policy(None, &proposal).is_none());
        assert!(base_exception_policy(Some(&base), &proposal)
            .unwrap()
            .exceptions
            .is_empty());
        assert_eq!(
            base_exception_policy(Some(&proposal), &base)
                .unwrap()
                .exceptions
                .len(),
            1
        );
    }

    #[test]
    fn maintenance_requires_a_newer_baseline_and_cannot_revert() {
        let stabilization = read_policy("mode = 'stabilization'\npublished = '0.19.0'").unwrap();
        let premature = read_policy("mode = 'maintenance'\npublished = '0.19.0'").unwrap();
        let maintenance = read_policy("mode = 'maintenance'\npublished = '0.20.0'").unwrap();
        assert!(validate_transition(Some(&stabilization), &premature).is_err());
        assert!(validate_transition(Some(&stabilization), &maintenance).is_ok());
        assert!(validate_transition(Some(&maintenance), &stabilization).is_err());
        assert!(validate_transition(Some(&maintenance), &premature).is_err());
    }
}
