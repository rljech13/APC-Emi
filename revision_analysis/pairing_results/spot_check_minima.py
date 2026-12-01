"""Coordinate check of the shortest whole-chain minima reported in the new tables."""
from pathlib import Path
import hashlib
import json
import sys
import gemmi
import numpy as np
import scipy
from scipy.spatial.distance import cdist

ROOT = Path(__file__).resolve().parent
REPO = Path(__file__).resolve().parents[2]
AUDIT = REPO / 'revision_analysis/inputs/audited_model_data.json'
digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
before = digest(Path(__file__))
data = json.loads(AUDIT.read_text())
results = []
for screen in ['S1', 'S2b']:
    row = min([r for r in data['models'] if r['screen'] == screen and r['primary_pair'] >= .5], key=lambda r: r['min_AB_A'])
    path = REPO / row['CIF']
    assert digest(path) == row['CIF_sha256']
    model = gemmi.read_structure(str(path))[0]
    chains = []
    for chain in ['A', 'B']:
        atoms = [(res, atom) for res in model[chain] for atom in res if atom.element.name not in {'H', 'D'}]
        chains.append(atoms)
    a, b = [np.array([[atom.pos.x, atom.pos.y, atom.pos.z] for res, atom in atoms]) for atoms in chains]
    dist = cdist(a, b)
    i, j = np.unravel_index(dist.argmin(), dist.shape)
    measured = float(dist[i, j])
    assert abs(measured - row['min_AB_A']) < 1e-8
    r1, a1 = chains[0][i]
    r2, a2 = chains[1][j]
    results.append({'screen': screen, 'model_key': row['model_key'], 'CIF_sha256': digest(path),
                    'reported_min_A': row['min_AB_A'], 'coordinate_min_A': measured,
                    'atoms': [f'A:{r1.seqid}:{r1.name}:{a1.name}', f'B:{r2.seqid}:{r2.name}:{a2.name}']})
assert before == digest(Path(__file__))
(ROOT / 'coordinate_spot_checks.json').write_text(json.dumps({'script_sha256': before, 'results': results,
    'python': sys.version, 'gemmi': gemmi.__version__, 'scipy': scipy.__version__}, indent=2) + '\n')
print(json.dumps(results))
