import itertools
import random
import unittest
from fractions import Fraction as F
from bounds import mass_bounds


def reference(times,obs,k,cap):
    """Brute integration of original, unswept cones across all intersections."""
    mass=F(0)
    for start,end in zip(times,times[1:]):
        lines=[(k, v-k*t) if t<=start else (-k,v+k*t)
               for t,v in zip(times,obs)]
        if cap is not None:
            lines.append((F(0),cap))
        ts={start,end}
        for (a,b),(c,d) in itertools.combinations(lines,2):
            if a!=c:
                p=(d-b)/(a-c)
                if start<p<end:
                    ts.add(p)
        ts=sorted(ts)
        ys=[min(m*x+b for m,b in lines) for x in ts]
        mass+=sum((a+b)*(t-s)/2 for a,b,s,t in zip(ys,ys[1:],ts,ts[1:]))
    return mass


class Bounds(unittest.TestCase):
    def test_examples(self):
        for ts,expected in [(range(0,25,6),"16.8"),([0,1,2,3,24],"46.8"),
                            (range(0,25,3),"9.6")]:
            self.assertEqual(mass_bounds([(t,0,".1") for t in ts],".4"),(0,F(expected)))

    def test_cap(self):
        self.assertEqual(mass_bounds([(t,0,".1") for t in range(0,25,6)],".4",1),
                         (0,F("15.9")))

    def test_constant(self):
        self.assertEqual(mass_bounds([(0,2,4),(5,1,3)],0),(10,15))

    def test_incompatible(self):
        with self.assertRaises(ValueError):
            mass_bounds([(0,0,1),(1,3,4)],1)
        with self.assertRaises(ValueError):
            mass_bounds([(0,1,4),(1,1,4)],1,0)

    def test_positive_lower(self):
        self.assertEqual(mass_bounds([(0,2,2),(4,2,2)],1),(4,12))

    def test_sweeps_against_all_cones(self):
        rng=random.Random(16)
        for _ in range(200):
            ts=[F(0)]+sorted(F(t) for t in rng.sample(range(1,30),4))
            k=F(rng.randint(0,5),3)
            center=rng.randint(2,8)
            lo=[F(max(0,center-rng.randrange(5))) for t in ts]
            hi=[F(center+rng.randrange(6)) for t in ts]
            cap=None if rng.randrange(2) else F(center+1)
            want=(-reference(ts,[-x for x in lo],k,F(0)),reference(ts,hi,k,cap))
            self.assertEqual(mass_bounds(list(zip(ts,lo,hi)),k,cap),want)


if __name__=="__main__":
    unittest.main()
