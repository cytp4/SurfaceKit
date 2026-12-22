"""Windows windowless entry; locate the checkout without relying on cwd."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from surface_workflow.web.desktop import main
main()
