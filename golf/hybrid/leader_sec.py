"""Port of Match/NumSec.lean (leader S=2,761) security sum, to see where the budget goes.
Units: 2^-127. Tables from S2795/Targets.lean."""
import json, math
from fractions import Fraction as F
T=json.load(open('tables.json'))
Mt,Mf,Pt,Hc,Lc=T['Mt'],T['Mf'],T['Pt'],T['Hc'],T['Lc']
Pu=[r[:2]+[r[2]*1001//1000]+r[3:] for r in Pt]
at2=lambda t,k,j: t[k][j] if k<len(t) and j<len(t[k]) else 0
A=140; N=[512,960,512,416]; deep=[512,896,512,320]
fs=[600361,83,3,1]; fw=[600361,145,13,6]
O1,O3=19,17; RAW=85; W1=W2=W3=57; T_MSG=138600; K_MSG=10417607467
Z1=5*deep[1]+6*(N[1]-deep[1]); Z3=5*deep[3]+6*(N[3]-deep[3]); Z=2**18*Z1*Z3
npos=[2**18*deep[1]*deep[3], 2**18*(deep[1]*(N[3]-deep[3])+(N[1]-deep[1])*deep[3]), 2**18*(N[1]-deep[1])*(N[3]-deep[3])]
base=O1*O3*173*167*143; Q2=2**W2//47**6
acc=F(2**RAW*base*47**12*Q2*K_MSG,2**256)
c=F(2**59+A,A*2**179)
bw=[36,512*36,512*Z1*6,2**18*Z1*6]
Zm=Z-sum(bw[i]*(fs[i]-1) for i in range(4)); Zw=Z-sum(bw[i]*(fw[i]-1) for i in range(4))
Y=[Z,Zm,Zw]; slot=[25,30,36]; own=[16,32,64]
LD=2**40+2**31+2**20
ex=[(12000378012501113221594273, 71414072844939976111414895035462182119516395), (12000607288617955791212872, 71400530253245203030338812068432661048751267), (12169042604224831151529772, 62114463492023779841816331977916760100390080), (14400453615001335865913128, 9808005515522587113682947054215526907256537), (14400728746341546949455446, 9805773631137136063883181396046456439730296), (14602851125069797381835726, 8296051221804157247534108010580660477734632), (17280544338001603039095754, 905601181461590105677648638718938430811110), (17280874495609856339346536, 905353895572137397647980837944268302338117), (17523421350083756858202872, 740774200685006773996813961013848624867953)]
cdv=lambda a,b:(a+b-1)//b
fact=math.factorial
def pe(y,k,j): return cdv((LD*slot[k])**j*ex[3*k+y][1], fact(j)*Y[y]**j*2**40)
def wy(y,k,j): return cdv(501*max(pe(0,k,j),pe(2,k,j)),500) if y==2 else max(pe(0,k,j),pe(y,k,j))
def sh(y,k): return F(npos[k]*slot[k],Y[y])
def sm(n,g): return sum(g(i) for i in range(n))
def s3(g): return g(0)+g(1)+g(2)
def far(p,g,k): return sm(16,lambda i:p(k,65+i))*at2(Mf,k,0)*g(80)+sm(16,lambda i:p(k,81+i))*at2(Mf,k,1)*g(96)+sm(32,lambda i:p(k,97+i))*at2(Mf,k,2)*g(128)
def last(y): return F((LD*36)**129, fact(129)*Y[y]**129)
w1=lambda k,j: wy(1,k,j)
U=F(1,2**127)
kap=[5351117222,3210670334,1926402200]
muLo=s3(lambda k: sh(1,k)*sm(28,lambda i:w1(k,i+1)*at2(Mt,k,i+1))/2**320)
muHi=s3(lambda k: sh(1,k)*(sm(36,lambda i:w1(k,i+29)*at2(Mt,k,i+29))+far(w1,lambda _:1,k))/2**320)+last(1)
off=s3(lambda k: sh(1,k)*F(slot[k],Zm)*sm(28,lambda i:w1(k,i+1)*at2(Pu,k,i+1))/2**440/(own[k]*2**44))
D=F(47,100)/2**127
path=s3(lambda k: sh(1,k)*sm(28,lambda i:w1(k,i+1)*(at2(Hc,k,i+1)*2**33+kap[k]*at2(Lc,k,i+1)))/2**293)
shift=acc*muLo-c+D
quad=(acc**2*(off+muLo**2/10**6)+shift**2)/(4*D)
Bs=c+quad+acc*path+acc*muHi
fire=F(1,10**4)/2**127
hb=F(npos[2]*128)*(F(LD*36,Zm*1024))**8+F(1,2**19)
half=c*(hb/2+F(1,2**40))
Btot=Bs+fire+half
# per-tier mean coverage (unweighted Poisson load), for reference
def meancov(k,y=1): return sm(64,lambda i:w1(k,i+1)*at2(Mt,k,i+1))/F(2**320)
f=lambda x: float(x/U)
print('acc 1/%.1f  c %.5f  D %.4f'%(1/float(acc),f(c),f(D)))
print('muLo bits %.3f  muHi bits %.3f  E[cov] (lo+hi) bits %.3f'%(-math.log2(muLo),-math.log2(muHi),-math.log2(muLo+muHi)))
for k in range(3): print(' tier',k,'share',float(sh(1,k)),'mean cov bits %.3f'%-math.log2(meancov(k)))
print('a*muLo %.4f  a*muHi %.5f  a*path %.5f  quad %.5f  shift %.4f'%(f(acc*muLo),f(acc*muHi),f(acc*path),f(quad),f(shift)))
print('Bs %.5f fire %.5f half %.6f Btot %.5f  (limit ~ SN 0.99953 less bill overhead)'%(f(Bs),f(fire),f(half),f(Btot)))
lin=c+acc*(muLo+muHi)
print('linear-route Bs = c + a*E[cov] = %.5f'%f(lin))
json.dump(dict(acc=float(acc),c=f(c),muLo=float(muLo),muHi=float(muHi),Btot=f(Btot),half=f(half),fire=f(fire),
  tiers=[float(sh(1,k)) for k in range(3)]),open('leader_sec.json','w'))
d=json.load(open('leader_sec.json'))
d.update(tier_mean=[float(meancov(k)) for k in range(3)], path_units=f(acc*path), fire_units=f(fire), half_units=f(half))
json.dump(d,open('leader_sec.json','w'))
