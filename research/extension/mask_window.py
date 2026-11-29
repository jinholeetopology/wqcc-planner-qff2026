"""Verify the positive covariance expansion for repeated and different masks."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from pathlib import Path
import json

from mixed_masks import polynomial_moments, sign


def kernel(terms, records, mean):
    """One-stream centered, symmetric kernel of degree len(records)."""
    order = len(records)
    total = Fraction()
    for coefficient, masks in terms:
        for selected in combinations(range(len(masks)), order):
            untouched = prod(mean(mask) for i, mask in enumerate(masks) if i not in selected)
            symmetric = sum(prod(sign(z, masks[i]) - mean(masks[i]) for i, z in zip(selected, row))
                            for row in permutations(records)) / factorial(order)
            total += coefficient * untouched * symmetric
    return total


def gram_matrix(targets, degree, law, mean):
    matrix = [[Fraction() for _ in targets] for _ in targets]
    for record in product(range(len(law)), repeat=degree):
        probability = prod(law[z] for z in record)
        values = [kernel(t, record, mean) for t in targets]
        for i, a in enumerate(values):
            for j, b in enumerate(values):
                matrix[i][j] += probability * a * b
    return matrix


def main():
    law = tuple(map(Fraction, ('1/10', '3/10', '2/10', '4/10')))
    def mean(mask):
        return sum(p * sign(z, mask) for z, p in enumerate(law))

    targets = [[(Fraction(3,4), (1,1,2)), (Fraction(-1,5), (3,))],
               [(Fraction(2,3), (2,3)), (Fraction(1,4), (1,2)), (Fraction(-1,8), ())]]
    terms = [[(c,(masks,)) for c,masks in target] for target in targets]
    matrices = {b:gram_matrix(targets, b, law, mean) for b in (1,2,3)}
    for m in matrices.values():
        assert m[0][0] >= 0 and m[1][1] >= 0 and m[0][0]*m[1][1] >= m[0][1]**2
    for n in range(3,13):
        _, covariance = polynomial_moments(terms,[(n,mean)])
        expected = [[sum(m[i][j]/comb(n,b) for b,m in matrices.items())
                     for j in range(2)] for i in range(2)]
        assert covariance == expected
    result = dict(
        distribution=list(map(str,law)), verified_counts=list(range(3,13)),
        gram_matrices={b:[[str(v) for v in row] for row in m] for b,m in matrices.items()},
        check="Exact rational comparison with the mixed-mask injection matching formula, including off-diagonal covariance.",
    )
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)


if __name__ == '__main__':
    main()
