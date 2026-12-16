"""Sphinx configuration for MomentRT documentation."""

import os
import sys
from pathlib import Path
from martinpdes_docs import configure

package_name = "MomentRT"
docs_source = Path(__file__).resolve().parent
sys.path.insert(0, str(docs_source))
os.environ["MOMENTRT_SPHINX_GALLERY"] = "1"

featured = {
    "gallery/getting_started/skin_contact": {"title": "Model a skin contact sensor", "tags": ["skin", "tissue"]},
    "gallery/transport_models/compare_p3": {"title": "Compare P1, SP3 and P3"},
    "gallery/inverse_problems/banana_depth": {"title": "Explore the sensitivity banana in 3D", "tags": ["adjoint", "skin"]},
    "gallery/transport_models/transient_p1": {"title": "Follow a light pulse", "tags": ["transient"]},
}
globals().update(
    configure(
        project=package_name,
        package=package_name,
        version="auto",
        author="Martin Poinsinet de Sivry-Houle",
        repository=f"MartinPdeS/{package_name}",
        logo="../images/logo-light.svg",
        favicon="../images/radiance.svg",
        html_theme_options={
            # Keep the live switcher without blocking local builds on an unbounded HTTP request.
            "check_switcher": False,
            "logo": {
                "image_light": "../images/logo-light.svg",
                "image_dark": "../images/logo-dark.svg",
            },
        },
        prefer_installed_package=True,
        docs_root=docs_source,
        profile="scientific-gallery",
        projects={"PyMieSim": "https://martinpdes.github.io/PyMieSim/", "DeepPeak": "https://martinpdes.github.io/DeepPeak/", "TypedUnit": "https://martinpdes.github.io/TypedUnit/"},
        homepage={
            "eyebrow": "Python documentation",
            "description": "Simulate light transport in scattering media with diffusion and spherical harmonic models.",
            "links": {"Get started": "getting_started", "Explore examples": "gallery/index"},
            "install": "pip install MomentRT",
            "image": "_static/light-volume.svg",
            "image_alt": "Nested contours show how the P1 fluence rate decreases with distance from an 850 nm source in layered skin. The simulated detector collects 12.46 µW from a 1 mW source.",
            "featured": list(featured),
        },
        gallery={"index": "gallery/index", "card_width": 238, "examples": featured},
        gallery_sections=[
            "getting_started",
            "samples_and_meshes",
            "sources_and_detectors",
            "spectral",
            "transport_models",
            "parameter_studies",
            "validation",
            "inverse_problems",
        ],
        gallery_default_thumb=str(docs_source / "_static" / "images" / "sample-geometry.png"),
        gallery_options={
            "image_scrapers": ("matplotlib", "gallery_config.plotly_scraper"),
            "abort_on_example_error": True,
            "capture_repr": (),
        },
        logo_text="",
        logo_alt_text="MomentRT deterministic light transport",
        html_css_files=["layout.css"],
        autodoc_default_options={
            "members": True,
            "member-order": "bysource",
        },
    )
)

# Class pages own their member documentation; avoid numpydoc-generated links
# to separate method pages that are not built by this reference.
numpydoc_show_class_members = False
