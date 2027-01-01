//! Maintained in Atlas tools/xtask-figures/src.
use super::{check, prebook, FIGURE_SPECS};
use anyhow::Result;
use std::fmt::Write;
use std::fs;

#[test]
fn committed_book_matches_the_catalog() -> Result<()> {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    check(&root)
}

#[test]
fn verification_rejects_inventory_and_content_drift_without_rewriting() -> Result<()> {
    let root = crate::fixture::temp_root();
    let book = root.join("docs/book");
    let dir = book.join("figures");
    fs::create_dir_all(dir.join("appendix"))?;
    fs::write(dir.join("appendix/chapter.svg"), "<svg/>")?;
    let mut links = String::new();
    for spec in FIGURE_SPECS {
        fs::write(dir.join(spec.name), "<svg/>")?;
        writeln!(links, "[{}](figures/{})", spec.name, spec.name)?;
    }
    fs::write(book.join("SUMMARY.md"), &links)?;
    fs::write(book.join("README.md"), "")?;
    prebook(&root, false)?;
    let manifest = dir.join("MANIFEST.json");
    let saved = fs::read(&manifest)?;
    check(&root)?;
    let file = dir.join(FIGURE_SPECS[0].name);
    fs::remove_file(&file)?;
    assert!(check(&root).is_err());
    assert!(prebook(&root, false).is_err());
    fs::create_dir(&file)?;
    assert!(check(&root).is_err());
    fs::remove_dir(&file)?;
    fs::write(&file, "<SVG/>")?;
    assert!(prebook(&root, true).is_err());
    assert!(check(&root).is_err());
    assert_eq!(fs::read(&manifest)?, saved);
    fs::write(&file, "<svg/>")?;
    fs::write(dir.join("extra.SVG"), "<svg/>")?;
    assert!(check(&root).is_err());
    fs::remove_file(dir.join("extra.SVG"))?;
    fs::write(book.join("SUMMARY.md"), "[extra](figures/extra.svg)")?;
    assert!(check(&root).is_err());
    fs::write(book.join("SUMMARY.md"), links)?;
    fs::write(&manifest, "[]\n")?;
    assert!(check(&root).is_err());
    assert_eq!(fs::read(&manifest)?, b"[]\n");
    fs::remove_file(&manifest)?;
    assert!(prebook(&root, true).is_err());
    assert!(!manifest.exists());
    prebook(&root, false)?;
    assert_eq!(fs::read(&manifest)?, saved);
    fs::remove_dir_all(root)?;
    Ok(())
}
