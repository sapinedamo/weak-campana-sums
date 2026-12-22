"""One-profile proof of the nine order-six cases. Run with repository path.
Only the constants are checked here. The signed list is not read.
"""
import sys
sys.dont_write_bytecode = True
from order_six import improve, F, HERE, csv
from refine import ell, endpoint

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def lower(n):
    return F(ell(n), 1024)


with open(HERE / "weights.csv") as stream:
    second = list(csv.reader(stream))[1]
s, q, c, a, ordinary, ternary = improve(second)
assert (s, q, c, a) == (92030, 110962, 744287, 119602)
assert ternary[6] == 1610392
assert [5*ordinary[200000], ordinary[6], ordinary[7], ordinary[8]] == [
    753115, 253261, 466327, 657424]
assert 6*72873*lower(3) > 692000
assert 692000 + 6*22425*lower(23) > 1300000
assert q*5*lower(5) > 1202000
assert ordinary[6]*lower(5) > 578000
assert ordinary[6]*lower(35) > 1202000
assert 5*ordinary[200000]*lower(5) > 1202000
assert ordinary[7]*lower(7) > 1202000
assert ordinary[8]*lower(5) > 1202000
assert ordinary[6]*lower(23) > 1145000

for D, ceilings in [(F('.692'), [1202000, 1140000]),
                    (F('1.300'), [1129000, 1129000])]:
    for h, ceiling in zip((F('144.06'), F('149.212')), ceilings):
        _, z, f = endpoint(h, D)
        upper = c + f + q*z - s*h - ternary[6]*lower(3)
        assert upper < ceiling and upper-c+a < 578000
        print('D >=', D, 'h', h, 'upper (millionths) C, A',
              -((-upper)//1), -((c-a-upper)//1))

print('All endpoint and cost tests passed.')
