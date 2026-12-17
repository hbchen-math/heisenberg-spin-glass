"""Rational checks for the angular gain. No external dependencies."""
from fractions import Fraction as F
from itertools import permutations
from math import isqrt

def check_slots(part):
    loops, idx=[],0
    for k in part:
        loops.append(tuple(range(idx,idx+k)))
        idx+=k
    adjacent={frozenset((loop[i-1],loop[i])) for loop in loops for i in range(len(loop))}
    good=special=0
    for perm in permutations(range(6)):
        if any(frozenset(perm[i:i+2]) in adjacent for i in (0,2)):
            continue
        good+=1
        if part==(6,) or (part==(4,2) and set(perm[4:6])==set(loops[1])):
            special+=1
    val=F(good+3*special,720)
    print(part, F(good,720),F(special,720),val)
    assert val <= (F(8,5) if part==(6,) else F(2,3))

for part in [(6,),(4,2),(3,3),(2,2,2)]:
    check_slots(part)

M,w=F('.65'),F('.055')
assert F(2,3)+F(14,15)*M < F('1.129')**2
def exptail(x):
    assert 0 <= x < 3
    return x*x/(2*(1-x/3))
assert F('1.129')+2*(w+exptail(w)) < F('1.25')*(1-exptail(w))
r=F('.3')
x=F('1.6')*r*r
assert F('3.2')+F('3.2')*(1+x/(2*(1-x/3))) < F('6.8')
assert F('.75') - 7*r*r > 0
assert F('.75')*(r-r*r/2)-7*(r**3/3-r**4/4) > F('.14')

def check(L,K,c,b,gap,threshold):
    L,K,c,b,gap,threshold=map(F,[L,K,c,b,gap,threshold])
    u=F(1+isqrt(int(8*K*L**3*gap*10**22)),10**11)
    assert u < F('.2')
    bound=L*F('.43')*u/(1-u/2)+c*(1+b*u/2+5*u**2/(24*(1-u/2)))
    assert bound < threshold
    print('Budget',float(gap),'improved transfer <',float(threshold),'u <=',float(u))
check('3.24','1.27','.795','.61','.000026','.95818')
check('3.24','1.27','.795','.61','.000040','.99997')
check('3.28','1.28','.810','.62','.000032','.99935')
L,z,Y=F('3.24'),F('.013'),F('1.91')
mu=1-F('.292')*L
kappa=3*F('3.15')*mu/4
assert (Y-F('1.034')*F('1.8'))**2 > L*L*F('.000026')*((1-2*mu)/kappa+1/F('.63'))
p=L*z/2
w=F('1.633')*p
c=F('.406')*Y+F('.91')*L*Y*z/8+F('1.84')*L*L*Y*z*z/48
c+=F('.46')*F('1.633')**5*L*p**3/(48*(1-w/5))
assert c/(1-exptail(w)) < F('.786')
print('Sharper scalar mean cap verified')
