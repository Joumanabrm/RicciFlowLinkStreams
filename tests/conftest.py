import os
import sys

import matplotlib

matplotlib.use("Agg")

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))
DONNEES = os.path.join(RACINE, "donnees")
