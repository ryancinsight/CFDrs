//! Maintained in Atlas tools/xtask-figures/src. Only the catalog is book-specific.
mod links;
mod manifest;
#[cfg(test)]
mod tests;

use crate::prebook::FIGURE_SPECS;
use anyhow::Result;
use serde::Serialize;
use std::path::Path;

/// A hand-authored, top-level figure. Example metadata describes provenance.
/// The inventory does not execute examples or validate scientific content.
pub(crate) struct FigureSpec {
    pub name: &'static str,
    pub source_example: Option<ExampleRef>,
    pub summary: &'static str,
}

#[derive(Serialize)]
pub(crate) struct ExampleRef {
    pub crate_name: &'static str,
    pub example_name: &'static str,
}

pub(crate) fn check(root: &Path) -> Result<()> {
    let book = root.join("docs/book");
    manifest::process(&book.join("figures"), true)?;
    links::verify(&book)
}

pub(crate) fn prebook(root: &Path, check_only: bool) -> Result<()> {
    let directory = root.join("docs/book/figures");
    let entries = manifest::process(&directory, check_only)?;
    println!(
        "prebook: verified {} figures under {}",
        entries.len(),
        directory.display()
    );
    for entry in entries {
        let source = entry.source_example.as_ref().map_or_else(
            || "schematic".to_owned(),
            |e| format!("{}::{}", e.crate_name, e.example_name),
        );
        println!(
            "  - {:<32} {:>7}B  sha256:{}  ({source})",
            entry.name, entry.bytes, entry.sha256
        );
    }
    println!("manifest: {}", directory.join("MANIFEST.json").display());
    Ok(())
}
