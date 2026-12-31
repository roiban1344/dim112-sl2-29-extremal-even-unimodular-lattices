"""Check both rational eigenspace intersections of L112.15 through norm 8."""

from pathlib import Path
import sys

from sage.all import ZZ, load

from involutive_neighbor_check import compile_enumerator, reduce, run_enumerator


def main():
    sign = int(sys.argv[1])
    bound = int(sys.argv[2]) if len(sys.argv)>2 else 4
    assert sign in (0, 2)
    assert bound in (3, 4)
    forms = load('quaternion-split.sobj')[2]
    form = (forms[sign]/2).change_ring(ZZ)
    assert form.det() == 29**2
    _, form = reduce(form, 20)
    print(f'Rank {form.nrows()}, determinant {form.det()}, min diagonal {min(form.diagonal())}', flush=True)
    executable = compile_enumerator(str(Path(__file__).resolve().parent/'build-orbit'))
    print(run_enumerator(executable, form.rows(), bound, max_print=0), flush=True)


if __name__ == '__main__':
    main()
