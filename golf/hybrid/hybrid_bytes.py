"""Byte estimate for leader-FTS + ring-middle hybrids that pay the linear term a*E[cov].
Leader certified constants come from leader_sec.py (port of Match/NumSec.lean, S=2,761).
Hybrid coverage per tier = leader certified tier mean * 2^-(hybrid model bits - leader model bits),
both model numbers from combine.py (same model, same tiers), so only the ratio is used."""
import json, math
L=json.load(open('leader_sec.json'))
LEADM={16:109.27,32:109.18,64:108.13}
acc=L['acc']; U127=2.0**-127; budget=L['Btot']
cands={
 33:('(8,3,9)x3 + (7,4,11)x6',{16:108.39,32:108.93,64:108.45}),
 34:('(7,4,11)x7 + (9,3,10)x2',{16:111.01,32:111.51,64:110.98}),
 35:('(7,4,11)x8 + (9,3,11)x1',{16:113.35,32:113.81,64:113.24}),
}
VALS=168
def need_A(cmax):
    if cmax<=0.52: return None
    A=100
    while (2**59+A)/(A*2**179)/U127 > cmax: A+=1
    return A
def H1_for(A):
    c=(2**59+A)/(A*2**179); H=100
    while 1/(H*2**121)+1/2**128+1/2**184 > c: H+=1
    return H
rows=[]
for keep_path in (True,False):
    print('--- a*path term kept (conservative)' if keep_path else '--- a*path term dropped')
    for D,(lab,mb) in cands.items():
        Ecov=sum(L['tiers'][k]*L['tier_mean'][k]*2**-(mb[U]-LEADM[U]) for k,U in enumerate((16,32,64)))
        aE=acc*Ecov/U127
        other=L['fire_units']+L['half_units']+(L['path_units'] if keep_path else 0)
        cmax=budget-aE-other
        A2=need_A(cmax)
        if A2 is None: print(f'D={D}: a*E {aE:.3f} leaves c<={cmax:.3f}, below the guard floor'); continue
        H2=H1_for(A2); nv=VALS-(36-D)
        dbits=-(36-D)*(121+math.log2(A2))+nv*math.log2(A2/140)+math.log2(H2/155)
        print(f'D={D} {lab}: E[cov] 2^-{-math.log2(Ecov):.2f}, a*E {aE:.4f}, c<={cmax:.4f} -> A={A2} H1={H2}, {dbits/8:+.1f} B -> S~{2761+dbits/8:.0f}')
print('--- sensitivity: certified bound g bits weaker than the model on the ring part (path kept)')
for D in (34,35):
    lab,mb=cands[D]
    for g in (0,0.5,1,1.5,2,3):
        Ecov=sum(L['tiers'][k]*L['tier_mean'][k]*2**-(mb[U]-LEADM[U]-g) for k,U in enumerate((16,32,64)))
        aE=acc*Ecov/U127; cmax=budget-aE-L['fire_units']-L['half_units']-L['path_units']
        A2=need_A(cmax)
        if A2 is None: print(D,g,'no'); continue
        H2=H1_for(A2); nv=VALS-(36-D)
        dbits=-(36-D)*(121+math.log2(A2))+nv*math.log2(A2/140)+math.log2(H2/155)
        print(f'  D={D} g={g}: a*E {aE:.3f} A={A2} H1={H2} -> S~{2761+dbits/8:.0f}')
