"""Render a figure module's make() and run the figure-style checks (development aid; not needed to build the figures)."""
import glob as _glob, os, pathlib, sys, importlib
_plugins = os.environ.get("CS_PLUGINS") or os.environ.get("HOME", "") + "/.claude/plugins/synced/*"
try:
    _helper_files = [f for g in ("", "~g*") for f in _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f)]
    exec(pathlib.Path(max(_helper_files, key=os.path.getctime)).read_text(encoding="utf-8"))
except (OSError, ValueError):
    print("figure helpers not loaded"); check_figure = None
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
mod = importlib.import_module(sys.argv[1]); fig, out = mod.make()
if check_figure: check_figure(fig, out, final_width_in=7.2, min_pt=7)
