"""Verify crates.io origins and the numerical types used by all solvers."""
from pathlib import Path
import json
import subprocess
import tomllib

REGISTRY = "registry+https://github.com/rust-lang/crates.io-index"
ROOTS = {Path(path).name for path in tomllib.loads(
    Path("Cargo.toml").read_text())["workspace"]["members"]}
SHARED = {
    "eunomia": "0.14", "leto": "0.58", "leto-ops": "0.63",
    "aequitas": "0.14", "athena-core": "0.9", "athena-leto": "0.10",
    "hephaestus-core": "0.53", "hephaestus-wgpu": "0.51",
    "harmonia-coupling": "0.4", "horae-time": "0.10",
    "gaia-mesh": "0.17", "gaia-cartesian": "0.7",
    "apollo-fft": "0.35", "apollo-leto-interop": "0.25",
    "apollo-nufft": "0.16", "hermes-simd": "0.13",
}


def check(packages, numerical):
    by_name = {}
    for package in packages:
        name = package["name"]
        by_name.setdefault(name, []).append(package)
        if name in ROOTS and "source" not in package:
            continue
        if package.get("source") != REGISTRY or not package.get("checksum"):
            raise ValueError(f"{name} must resolve from crates.io")

    def resolve(ref):
        name, *rest = ref.split()
        matches = [p for p in by_name.get(name, [])
                   if not rest or p["version"] == rest[0]]
        if len(matches) != 1:
            raise ValueError(f"ambiguous or missing lock edge {ref}")
        return matches[0]

    def walk(roots):
        seen = set()
        todo = [resolve(root) for root in roots]
        while todo:
            package = todo.pop()
            name = package["name"]
            key = (name, package["version"])
            if key in seen:
                continue
            seen.add(key)
            for ref in package.get("dependencies", []):
                todo.append(resolve(ref))
        return seen

    # Check all edges, including optional GPU support. The external VTK
    # re-export is the sole I/O boundary. Any other route into a legacy
    # provider (including through another workspace crate) fails.
    if any(n == "ritk-vtk" for n, _ in numerical):
        raise ValueError("VTK reached by a non-VTK feature")
    vtk = walk(["ritk-vtk"])
    for name, line in SHARED.items():
        versions = [v for n, v in numerical if n == name]
        if len(versions) != 1 or not versions[0].startswith(line + "."):
            raise ValueError(f"{name} must resolve once on {line}.x, got {versions}")
        for package in by_name[name]:
            key = (name, package["version"])
            if key not in numerical and key not in vtk:
                raise ValueError(f"unexpected provider outside VTK: {key}")

    # The optional VTK re-export shares the solver mesh and its Cartesian frame.
    for name in (
        "gaia-mesh", "gaia-cartesian", "athena-core", "athena-leto",
        "harmonia-coupling", "horae-time", "hephaestus-core", "hephaestus-wgpu",
    ):
        resolve(name)
    for parent, required in {
        "harmonia-coupling": {"athena-core", "eunomia", "horae-time", "aequitas"},
        "athena-leto": {"athena-core", "leto", "leto-ops", "eunomia"},
        "hephaestus-wgpu": {"hephaestus-core", "leto", "leto-ops", "aequitas"},
        "apollo-nufft": {"apollo-fft", "leto", "aequitas"},
        "cfd-math": {"athena-leto", "leto", "leto-ops", "aequitas"},
        "cfd-core": {"hephaestus-wgpu", "gaia-mesh", "eunomia"},
        "cfd-schematics": {"gaia-mesh", "aequitas"},
        "ritk-vtk": {"gaia-mesh"},
        "cfd-3d": {"apollo-fft", "apollo-nufft"},
    }.items():
        refs = resolve(parent)["dependencies"]
        edges = {ref.split()[0] for ref in refs}
        for ref in refs:
            dep = resolve(ref)
            if dep["name"] in SHARED and (dep["name"], dep["version"]) not in numerical:
                raise ValueError(f"{parent} uses a different {ref}")
        if missing := required - edges:
            raise ValueError(f"{parent} missing {sorted(missing)}")


def metadata(*args):
    return json.loads(subprocess.check_output([
        "cargo", "metadata", "--locked", "--format-version", "1", *args,
    ]))


def solver_providers():
    # Cargo.lock coalesces optional dependency features across consumers.
    # Re-resolve without only the VTK re-export to identify the actual types.
    features = [
        f"{p['name']}/{f}" for p in metadata("--no-deps")["packages"]
        for f in p["features"] if (p["name"], f) != ("cfd-io", "vtk")
    ]
    graph = metadata("--features", ",".join(features))
    return {(p["name"], p["version"]) for p in graph["packages"]}


if __name__ == "__main__":
    check(tomllib.loads(Path("Cargo.lock").read_text())["package"], solver_providers())
