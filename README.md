# Ternary Noise Lab (model version 0.5)

Interactive lab comparing binary and balanced-ternary signalling and logic gates under physical noise.
Single self-contained page: `index.html` (no server, no dependencies).

## Layout
- `index.html` – the built page. Open it in a browser.
- `src/noise_lab_template.html` – page source. Gate (`gates.js`) and energy (`energy.js`) code are already inlined in it; `physics.js` is inserted at `//@@PHYSICS@@`.
- `src/build.py` – rebuilds `index.html`: `python3 src/build.py`
- `tests/` – Node checks: `node tests/physics_test.js` (must print ALL PASS), `gates_test.js`, `accuracy_test.js`.
- `figures/` – draft paper figures, plotting script and run record.

## Status
Draft research tool. Results are about this model, not measurements of a chip. See the "What this model includes and leaves out" section on the page.
