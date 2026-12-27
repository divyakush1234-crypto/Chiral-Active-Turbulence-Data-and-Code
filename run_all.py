"""Run each plot independently and report missing inputs separately."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
failed = []
for script in sorted(root.glob("fig_*/plot_*.py")):
    if script.name.startswith("plot_4e_") and not (
        list(script.parent.glob("om_*/Cfn.20")) or list(script.parent.glob("fig4e_[0-9]*.dat"))
    ):
        print("Skipping Figure 4e. Correlation data were not supplied.", flush=True)
        continue
    if subprocess.run([sys.executable, str(script)]).returncode:
        failed.append(script.name)
if failed:
    sys.exit("Failed scripts: " + ", ".join(failed))
print("Finished. See", root / "plots")
