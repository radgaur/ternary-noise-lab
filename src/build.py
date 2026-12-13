# Builds ../index.html by inserting the physics, gate and energy code into the page template.
from pathlib import Path
here = Path(__file__).parent
t = (here / "noise_lab_template.html").read_text(encoding="utf-8")
p = (here / "physics.js").read_text(encoding="utf-8")
assert "//@@PHYSICS@@" in t
(here.parent / "index.html").write_text(t.replace("//@@PHYSICS@@", p), encoding="utf-8", newline="\n")
print("built index.html")
