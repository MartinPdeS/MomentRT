MomentRT visual identity
========================

The Radiance wordmark pairs a warm source and its surrounding dots with
outlined lettering. The README and documentation share two SVGs.

* ``logo-light.svg`` appears on light backgrounds.
* ``logo-dark.svg`` appears on dark backgrounds.

Use ``radiance.svg`` for the standalone browser icon. Keep the two wordmarks
at the same aspect ratio and preserve their transparent backgrounds.

* ``readme-skin-system.png``, ``readme-skin-mesh.png``, and
  ``readme-skin-fluence.png``: 3D views captured from the executable skin
  contact-sensor example. After ``make docs``, regenerate them with
  ``.venv/bin/python tools/generate_readme_images.py`` using Playwright and
  Chromium.
