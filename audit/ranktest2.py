import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from ranktest import run
r9 = Fr(9)
def go(tag, K, th, w0, v0, w, H, cen):
    m = len(w)
    cs = {"same": [[Fr(-88 * j, 25)] * m for j in range(K)],
          "equal": [[Fr(0)] * m for j in range(K)],
          "diff": [[Fr(-88 * j, 25), Fr(5816 * j, 1699)][:m] for j in range(K)]}[cen]
    run(f"{tag} K={K} th={th} w0={w0} v0={v0} w={w} centres={cen}", m=m, K=K, theta=th, w0=w0, v0=v0, w=w, H=H,
        ys=[r9**j for j in range(K)], cs=cs)
# m = 2, all weights below theta*K*w0 = 20 : obstruction predicted for equal centres
go("m2-below", 2, Fr(1, 2), 20, 20, [3, 5], 120, "equal")
go("m2-below", 2, Fr(1, 2), 20, 20, [3, 5], 120, "same")
go("m2-below", 2, Fr(1, 2), 20, 20, [3, 5], 120, "diff")
# only the largest weight above theta*K*w0
go("m2-mixed", 2, Fr(1, 2), 20, 20, [3, 30], 240, "equal")
go("m2-mixed", 2, Fr(1, 2), 20, 20, [3, 30], 240, "same")
# both above
go("m2-above", 2, Fr(1, 2), 20, 20, [30, 90], 720, "equal")
go("m2-above", 2, Fr(1, 2), 20, 20, [30, 90], 720, "same")
# K = 3, theta = 2/3 (close to the manuscript's theta ~ 1), ratio 1/2: v0 = 2*3*(4/9)*w0
go("m2-K3", 3, Fr(2, 3), 3, 8, [9, 36], 216, "same")
go("m2-K3", 3, Fr(2, 3), 3, 8, [9, 36], 216, "equal")
