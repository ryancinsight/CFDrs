//! Local catalog for the shared Atlas book checks.
use super::figures::{ExampleRef, FigureSpec};

/// Authoritative figure list — kept synchronised with `SUMMARY.md` and
/// `README.md` figure indexes by hand.
///
/// The historical cfd-suite labels identify root example files. See #884.
pub const FIGURE_SPECS: &[FigureSpec] = &[
    FigureSpec {
        name: "poiseuille_parabolic_profile.svg",
        source_example: Some(ExampleRef {
            crate_name: "cfd-suite",
            example_name: "pipe_flow_validation",
        }),
        summary: "Plane Poiseuille parabolic profile u(y) = u_max (1 - (2y/H)^2), the 1-D analytical solution used as the laminar benchmark.",
    },
    FigureSpec {
        name: "cavity_streamfunction_contour.svg",
        source_example: Some(ExampleRef {
            crate_name: "cfd-suite",
            example_name: "cavity_validation",
        }),
        summary: "Lid-driven cavity primary-vortex streamfunction contours (Re ~ 100, square domain).",
    },
    FigureSpec {
        name: "residual_convergence_semilog.svg",
        source_example: Some(ExampleRef {
            crate_name: "cfd-suite",
            example_name: "turbulent_channel_flow",
        }),
        summary: "Semi-log L2 residual vs iteration, SIMPLE vs PISO (two corrector steps).",
    },
    FigureSpec {
        name: "channel_mesh_layout.svg",
        source_example: Some(ExampleRef {
            crate_name: "cfd-suite",
            example_name: "mesh_3d_integration",
        }),
        summary: "16 x 4 structured rectangular mesh layout with dy / dx labelled; boundary cells highlighted.",
    },
    FigureSpec {
        name: "reynolds_regime_map.svg",
        source_example: Some(ExampleRef {
            crate_name: "cfd-suite",
            example_name: "pipe_flow_validation",
        }),
        summary: "Pipe-flow Reynolds regime map: laminar (Re < 2300), transitional (2300 - 4000), turbulent (>= 4000).",
    },
    FigureSpec {
        name: "richardson_loglog.svg",
        source_example: Some(ExampleRef {
            crate_name: "cfd-validation",
            example_name: "richardson_convergence",
        }),
        summary: "Richardson extrapolation: log L2 error vs log grid spacing, with 2nd-order reference slope.",
    },
    FigureSpec {
        name: "architecture_stack.svg",
        source_example: None,
        summary: "CFDrs layered architecture on the Atlas stack: validation / optim / python top, dimensional schemes mid, core / math / io core, Atlas leto / hephaestus / coeus substrate below.",
    },
];
