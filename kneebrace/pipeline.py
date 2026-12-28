"""The full build: hinge -> parts -> checks, moulds, print files and drawings."""
import json
import time
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

from . import assembly, hinge, mould, printing, production
from .checks import cuff_gap, fasteners, motion
from .config import ROOT

# Independent steps that only read the assembled model, longest first.
STEPS = (mould.run, production.run, motion.run, fasteners.run, printing.run, cuff_gap.run)


def attempt(step, design):
    """Run one step and return (result, error): one failed check must not hide the others."""
    try:
        return step(design), None
    except Exception as error:                                # collected and shown by build()
        return {}, f'{step.__module__.split(".", 1)[1]}: {type(error).__name__}: {error}'


def build(design):
    """Returns the exit code. The report is written only if every step has passed."""
    start = time.time()
    report = dict(design=design.name, hinge=hinge.build(design), **assembly.build(design))
    # An executor instead of a Pool: its workers may start processes of their own, as the mould step does.
    with ProcessPoolExecutor(4, mp_context=get_context('spawn')) as pool:
        results = list(pool.map(attempt, STEPS, [design] * len(STEPS)))
    for result, _ in results:
        report.update(result)
    errors = [error for _, error in results if error]
    if errors:
        print('\nFAILED\n' + '\n'.join(f'  {error}' for error in errors))
        return 1
    design.report_file.write_text(json.dumps(report, indent=1) + '\n')
    print(f'\nall checks passed in {time.time() - start:.0f} s; files are in {design.out.relative_to(ROOT)}/')
    return 0
