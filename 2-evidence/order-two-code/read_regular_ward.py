"""Evaluate the original-tag Ward equation at z=2 from the native cut data."""
import argparse
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path


def evaluate(batch):
    source = batch / 'ward_columns.py'
    spec = spec_from_file_location('physical_ward_columns', source)
    sewing = module_from_spec(spec)
    spec.loader.exec_module(sewing)
    particular = sum(sewing.triples('A', 2)[0])
    homogeneous = sum(sewing.triples('H', 2)[0])
    weights = (128, Fraction(16, 63), 8)
    for sectors in sewing.pair_totals(2, 'base'):
        homogeneous += sum(w * v for w, v in zip(weights, sectors, strict=True))
    if homogeneous == 0:
        raise ArithmeticError('The regular Ward row cannot select a coefficient')
    return {'tag': 'base', 'z': 2, 'A': str(particular), 'H': str(homogeneous),
            'ct_over_lambda_squared': str(-particular / homogeneous)}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('batch', type=Path,
                        help='extracted phase2-batch3 directory or the native cold-replay directory')
    print(json.dumps(evaluate(parser.parse_args().batch.resolve()), indent=2))
