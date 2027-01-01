//! Maintained in Atlas tools/xtask-figures/src.
use super::{ExampleRef, FIGURE_SPECS};
use anyhow::{ensure, Context, Result};
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::{collections::BTreeSet, fs, path::Path};

#[derive(Serialize)]
pub(super) struct Entry {
    pub name: &'static str,
    pub source_example: &'static Option<ExampleRef>,
    pub sha256: String,
    pub bytes: usize,
    summary: &'static str,
}

fn validate_files(dir: &Path) -> Result<()> {
    let mut missing: BTreeSet<_> = FIGURE_SPECS.iter().map(|s| s.name).collect();
    ensure!(
        missing.len() == FIGURE_SPECS.len(),
        "duplicate figure declaration"
    );
    // Remove each actual file exactly once. Nested chapter assets have a
    // separate inventory and are outside the two book indexes.
    for item in fs::read_dir(dir).with_context(|| format!("reading {}", dir.display()))? {
        let item = item?;
        let name = item.file_name();
        let path = Path::new(&name);
        if !path
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("svg"))
        {
            continue;
        }
        ensure!(
            item.file_type()?.is_file(),
            "expected regular SVG file: {}",
            item.path().display()
        );
        ensure!(
            name.to_str().is_some_and(|s| missing.remove(s)),
            "unlisted SVG figure: {}",
            item.path().display()
        );
    }
    ensure!(
        missing.is_empty(),
        "missing SVG figures in {}: {missing:?}",
        dir.display()
    );
    Ok(())
}

pub(super) fn process(dir: &Path, check_only: bool) -> Result<Vec<Entry>> {
    validate_files(dir)?;
    let mut entries = Vec::with_capacity(FIGURE_SPECS.len());
    for spec in FIGURE_SPECS {
        let path = dir.join(spec.name);
        let bytes = fs::read(&path).with_context(|| format!("reading {}", path.display()))?;
        entries.push(Entry {
            name: spec.name,
            source_example: &spec.source_example,
            sha256: format!("{:x}", Sha256::digest(&bytes)),
            bytes: bytes.len(),
            summary: spec.summary,
        });
    }
    // Declaration order and one final LF are part of the manifest contract.
    let mut expected = serde_json::to_vec(&entries)?;
    expected.push(b'\n');
    let path = dir.join("MANIFEST.json");
    match path.symlink_metadata() {
        Ok(metadata) => ensure!(
            metadata.is_file(),
            "expected regular file: {}",
            path.display()
        ),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound && !check_only => {}
        Err(error) => return Err(error).with_context(|| format!("inspecting {}", path.display())),
    }
    if check_only {
        let actual = fs::read(&path).with_context(|| format!("reading {}", path.display()))?;
        ensure!(
            actual == expected,
            "stale {}. Run cargo run --locked -p xtask -- prebook",
            path.display()
        );
    } else {
        fs::write(&path, expected).with_context(|| format!("writing {}", path.display()))?;
    }
    Ok(entries)
}
