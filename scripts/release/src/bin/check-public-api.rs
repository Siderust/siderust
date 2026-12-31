//! Require that every breaking change to the Rust API is declared.
//!
//! `cargo-semver-checks` compares the working tree with a Git revision. A
//! breaking change passes only when a commit after that revision declares it
//! with `!` or a `BREAKING CHANGE:` footer, so the release tooling can select
//! the right version and the changelog mentions it.

use std::process::{Command, ExitCode};
use std::sync::LazyLock;

use regex::Regex;

use siderust_release::default_root;

/// Exit status of `cargo semver-checks` when it finds a breaking change.
const FINDINGS: i32 = 100;

/// Feature selections with different public items.
const PROFILES: [(&str, &[&str]); 2] = [
    ("all features", &["--all-features"]),
    (
        "embedded-compact, no_std",
        &["--only-explicit-features", "--features", "embedded-compact"],
    ),
];

static DECLARED: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"(?m)^(?:[a-z]+(?:\([^)\n]*\))?!: |BREAKING[ -]CHANGE: )")
        .expect("valid built-in pattern")
});

fn declares_breaking_change(messages: &str) -> bool {
    DECLARED.is_match(messages)
}

fn run(baseline: &str) -> Result<ExitCode, String> {
    let root = default_root();
    let mut breaking = Vec::new();
    for (profile, features) in PROFILES {
        println!("Comparing the public API with {baseline} ({profile})");
        let status = Command::new("cargo")
            .current_dir(&root)
            .args(["semver-checks", "--package", "siderust"])
            .args(["--baseline-rev", baseline, "--release-type", "minor"])
            .args(features)
            .status()
            .map_err(|error| format!("cargo semver-checks did not start: {error}"))?;
        match status.code() {
            Some(0) => {}
            Some(FINDINGS) => breaking.push(profile),
            _ => return Err(format!("cargo semver-checks failed: {status}")),
        }
    }
    if breaking.is_empty() {
        println!("No breaking change found");
        return Ok(ExitCode::SUCCESS);
    }
    let log = Command::new("git")
        .current_dir(&root)
        .args(["log", "--format=%B", &format!("{baseline}..HEAD")])
        .output()
        .map_err(|error| format!("git did not start: {error}"))?;
    if !log.status.success() {
        return Err(String::from_utf8_lossy(&log.stderr).into_owned());
    }
    if declares_breaking_change(&String::from_utf8_lossy(&log.stdout)) {
        println!("Breaking changes are declared by a commit after {baseline}");
        return Ok(ExitCode::SUCCESS);
    }
    eprintln!(
        "The public API breaks with {}, but no commit after {baseline} uses `!` or a \
         `BREAKING CHANGE:` footer. Restore compatibility or declare the change.",
        breaking.join(" and ")
    );
    Ok(ExitCode::FAILURE)
}

fn main() -> ExitCode {
    let mut args = std::env::args().skip(1);
    let (Some(baseline), None) = (args.next(), args.next()) else {
        eprintln!("usage: check-public-api <baseline-revision>");
        return ExitCode::from(2);
    };
    run(&baseline).unwrap_or_else(|error| {
        eprintln!("{error}");
        ExitCode::from(2)
    })
}

#[cfg(test)]
mod tests {
    use super::declares_breaking_change;

    #[test]
    fn conventional_declarations_are_recognized() {
        for message in [
            "refactor(api)!: rename the search options",
            "feat!: drop a feature",
            "fix: correct a sign\n\nBREAKING CHANGE: the axis points south",
            "docs: a\n\nfeat(event)!: b",
        ] {
            assert!(declares_breaking_change(message), "{message}");
        }
    }

    #[test]
    fn ordinary_commits_do_not_declare_a_break() {
        for message in [
            "feat(api): add a constructor",
            "fix: handle the breaking change: gracefully",
            "docs: explain BREAKING CHANGE footers",
            "",
        ] {
            assert!(!declares_breaking_change(message), "{message}");
        }
    }
}
