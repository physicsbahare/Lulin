"""Solve reference source lists locally with astrometry.net 2MASS indices."""
import json
from pathlib import Path
import sys
from astrometry import Solver, PositionHint, SizeHint, SolutionParameters, batches_generator

out = Path(__file__).resolve().parent
stars = json.loads(Path(sys.argv[1]).read_text())
with Solver(sorted((out/'index').glob('*.fits'))) as solver:
    solution = solver.solve(stars, SizeHint(0.24, 0.65), PositionHint(0.448, 53.3885, 1),
                            SolutionParameters(sip_order=2, slices_generator=batches_generator(60), maximum_matches=1))
    if not solution.has_match():
        raise RuntimeError('Astrometry.net did not find a solution')
    Path(sys.argv[2]).write_text(solution.to_json())
    print(solution.best_match())
