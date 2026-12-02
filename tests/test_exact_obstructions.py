from fractions import Fraction

def test_ghz_downward_flow_obstruction_exact():
    n=4; full=(1<<n)-1
    h=[Fraction(1) if A in (0,full) else Fraction(1,2) for A in range(16)]
    m=[]
    for J in range(16):
        m.append(sum(((-1)**(J.bit_count()-A.bit_count()))*h[A]
                     for A in range(16) if A&J==A))
    expected={0:Fraction(1),1:Fraction(-1,2),2:Fraction(1,2),3:Fraction(-1,2),4:Fraction(1)}
    assert all(x==expected[J.bit_count()] for J,x in enumerate(m))
    assert sum(m[J] for J in range(16) if J.bit_count()>=3)==-1
    assert all(Fraction(1)>=x for x in h)  # z_empty=1 is feasible.
    assert sum(m)==1
