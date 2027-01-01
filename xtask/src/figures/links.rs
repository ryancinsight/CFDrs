//! Maintained in Atlas tools/xtask-figures/src.
use super::FIGURE_SPECS;
use anyhow::{ensure, Context, Result};
use std::{collections::BTreeSet, fs, path::Path};

/// Borrow names from the two indexes. Chapter subdirectories are independent.
fn references(text: &str) -> impl Iterator<Item = (usize, &str)> {
    text.lines().enumerate().flat_map(|(line, value)| {
        value
            .split(|c: char| c == ')' || c.is_ascii_whitespace())
            .filter_map(move |segment| {
                let (_, name) = segment.split_once("figures/")?;
                (!name.contains('/')
                    && Path::new(name)
                        .extension()
                        .is_some_and(|ext| ext.eq_ignore_ascii_case("svg")))
                .then_some((line + 1, name))
            })
    })
}

pub(super) fn verify(book: &Path) -> Result<()> {
    let read = |file: &str| {
        let path = book.join(file);
        fs::read_to_string(&path).with_context(|| format!("reading {}", path.display()))
    };
    let summary = read("SUMMARY.md")?;
    let readme = read("README.md")?;
    let declared: BTreeSet<_> = FIGURE_SPECS.iter().map(|spec| spec.name).collect();
    let mut linked = BTreeSet::new();
    let mut unknown = Vec::new();
    for (file, text) in [("SUMMARY.md", &summary), ("README.md", &readme)] {
        for (line, name) in references(text) {
            linked.insert(name);
            if !declared.contains(name) {
                unknown.push(format!("{file}:L{line}  ({name})"));
            }
        }
    }
    let missing: Vec<_> = declared.difference(&linked).collect();
    println!("check-figures: SSOT drift verification (SUMMARY.md + README.md vs FIGURE_SPECS)\n");
    println!("  FIGURE_SPECS entries  : {}", declared.len());
    println!("  Docs references       : {}", linked.len());
    println!(
        "  In sync (intersection): {}\n",
        declared.len() - missing.len()
    );
    if !unknown.is_empty() {
        println!(
            "DRIFT_DOCS_NOT_IN_SPECS: {} docs figure link(s) missing from FIGURE_SPECS:",
            unknown.len()
        );
        for item in &unknown {
            println!("  - {item}");
        }
    }
    if !missing.is_empty() {
        println!(
            "DRIFT_SPECS_NOT_IN_DOCS: {} FIGURE_SPECS entry(ies) not referenced in any docs file:",
            missing.len()
        );
        for name in &missing {
            println!("  - {name}");
        }
    }
    ensure!(
        unknown.is_empty() && missing.is_empty(),
        "book figure link drift"
    );
    println!("SSOT_IN_SYNC: every docs figure link is listed in FIGURE_SPECS.");
    Ok(())
}

#[test]
fn links_borrow_names_and_preserve_source_lines() {
    let input =
        "π [nested](figures/chapter/figures/a.svg)\n[a](figures/one.svg) [b](figures/two.SVG)";
    assert_eq!(
        references(input).collect::<Vec<_>>(),
        [(2, "one.svg"), (2, "two.SVG")]
    );
}
