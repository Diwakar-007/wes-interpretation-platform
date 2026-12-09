"""Look up HPO terms by text (helper for choosing demo phenotypes). Usage: python hpo_lookup.py "febrile seizure" ..."""
import sys
from pathlib import Path

from wesinterp.hpo import load_ontology

onto = load_ontology(Path.home() / "ngs-data" / "annotation" / "hpo" / "hp.obo")
for q in sys.argv[1:]:
    print(f"{q!r}: " + "; ".join(f"{tid} {name}" for tid, name in onto.search(q, limit=4)))
