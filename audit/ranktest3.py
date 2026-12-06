import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from ranktest import run
r9 = Fr(9)
# truncating log(1+t) at T = ceil(F w/v0) with F > 2/theta must not change the rank (Section 2 shift argument)
for tr in (None, Fr(9)):
    run(f"obstruction case, trunc_F={tr}", m=1, K=2, theta=Fr(1, 4), w0=10, v0=10, w=[3], H=240,
        ys=[r9**j for j in range(2)], cs=[[Fr(0)] for j in range(2)], trunc_F=tr)
for tr in (None, Fr(5)):
    run(f"m=2 mixed case, trunc_F={tr}", m=2, K=2, theta=Fr(1, 2), w0=20, v0=20, w=[3, 30], H=240,
        ys=[r9**j for j in range(2)], cs=[[Fr(0), Fr(0)] for j in range(2)], trunc_F=tr)
# a truncation that is too short (F < 1/theta) is NOT covered by the shift argument: show it can change the rank
run("obstruction case, trunc_F=1/2 (illegal, F < 1/theta)", m=1, K=2, theta=Fr(1, 4), w0=10, v0=10, w=[3], H=240,
    ys=[r9**j for j in range(2)], cs=[[Fr(0)] for j in range(2)], trunc_F=Fr(1, 2))
# largest in-threshold m = 1 test
run("set1 n=4 centres=prop", m=1, K=2, theta=Fr(1, 4), w0=1, v0=1, w=[48], H=192 * 4,
    ys=[r9**j for j in range(2)], cs=[[Fr(-88 * j, 25)] for j in range(2)])
