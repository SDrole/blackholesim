"""Independent covariant ideal-MHD tensor, Decimal reference fixtures."""
from decimal import Decimal as D, getcontext
from pathlib import Path

getcontext().prec = 80
rows = ["# rho u utilde[3] B[3] D S[3] tau flux_x[8]"]
for rho in map(D, ("0.01","1","100")):
    for temperature in map(D, ("0.01","1","10")):
        for speed in (0, 1, 10, 70):
            for direction in ((1, 0, 0), (0, -1, 0), (2, -1, 3), (2, -3, 6), (3, 2, 0)):
                for strength in map(D, ("0","0.01","1","100","1000")):
                    u = rho * temperature
                    p = u / 3
                    spatial = [D(speed)*D(x)/7 for x in (2,-3,6)]
                    w = (1 + sum(x*x for x in spatial)).sqrt()
                    vel = [w, *spatial]
                    B = [rho.sqrt()*strength*x for x in direction]
                    bt = sum(a*b for a,b in zip(B,spatial))
                    b = [bt, *((x+bt*y)/w for x,y in zip(B,spatial))]
                    b2 = sum(x*x for x in b[1:])-bt*bt
                    def tensor(m,n):
                        eta = (-1 if m == 0 else 1) if m == n else 0
                        return ((rho+u+p+b2)*vel[m]*vel[n]
                                +(p+b2/2)*eta-b[m]*b[n])
                    mass = rho*w
                    conserved = [mass, *(tensor(0,j) for j in (1,2,3)), tensor(0,0)-mass]
                    flux = [rho*vel[1], *(tensor(1,j) for j in (1,2,3)),
                            tensor(1,0)-rho*vel[1],
                            *(vel[1]*b[j]-vel[j]*b[1] for j in (1,2,3))]
                    rows.append(" ".join(format(float(x), ".17g") for x in
                                [rho,u,*spatial,*B,*conserved,*flux]))
Path(__file__).with_name("magnetic_reference.dat").write_text("\n".join(rows)+"\n",encoding="ascii")

