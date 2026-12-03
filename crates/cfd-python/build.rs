//! Configure linker arguments for the CFD Python extension.

fn main() {
    pyo3_build_config::add_extension_module_link_args();
}
