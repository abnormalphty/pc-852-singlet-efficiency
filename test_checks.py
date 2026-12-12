#!/usr/bin/env python3
"""Regression and rejection tests. Run alongside, never instead of, verify.py."""
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from fractions import Fraction as F
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parent))
import verify, lower, seven, equal, extended, square_one, bernstein, region
from geometry import group,I

class Tests(unittest.TestCase):
    def reject(self,fn,*args):
        with redirect_stdout(StringIO()),self.assertRaises(ArithmeticError):fn(*args)

    def test_interior_dip(self):
        # Positive at both ends, negative strictly inside.
        self.reject(bernstein.interval,[F(23,100),-1,1])
        self.reject(bernstein.rectangle,[[F(23,100),-1,1]],3)
        bernstein.rectangle([[F(26,100),-1,1]],3)

    def test_angular_dip(self):
        # 1+2(1-t^2)^3 cos(2 alpha) fails at t=0, cos alpha = 0.
        self.reject(bernstein.rectangle,[[1],[0],[2]],3)
        bernstein.rectangle([[3],[0],[2]],3)

    def test_ordinary_cap(self):
        data=verify.load('three')
        data['branches'][0]['cap']='1/200'
        self.reject(lower.check,data)

    def test_zonal_cap(self):
        data=verify.load('example')
        data['zonal_cap']='1/2'
        self.reject(lower.check,data)

    def test_parity(self):
        data=verify.load('example')
        data['branches'][0]['S'][0][1]=1
        self.reject(lower.check,data)

    def test_missing_vertex(self):
        data=verify.load('seven_one')
        data['vertices'].pop()
        self.reject(seven.one_perfect,data)

    def test_missing_bob_outcome(self):
        data=verify.load('seven_one')
        row=data['vertices'][1]
        row[1]='0'+row[1][1:]
        self.reject(seven.one_perfect,data)

    def test_duplicate_transfer(self):
        data=verify.load('seven')
        data['vertices'][0][2].append(data['vertices'][0][2][0])
        self.reject(seven.check,data)

    def test_fake_equal_strategy(self):
        data=verify.load('equal')
        data['mixture'][0]=['0'*31]*2
        self.reject(equal.finite_model,data,group())

    def test_perfect_bob_miss(self):
        data=verify.load('square_one')
        data['mixture'][0][1]='0'*31
        self.reject(square_one.model,data,group())

    def test_overflow_rejected(self):
        data=verify.load('compact')
        data['seeds'][0][0]=2**30
        self.reject(extended.inputs,data,group(),True)

    def test_interval_operations(self):
        a,b=I(F(-1,5),F(3,10)),I(F(1,7),F(1,2))
        for x in [a.lo,0,a.hi]:
            for y in [b.lo,F(1,3),b.hi]:
                for z,w in [(a*b,x*y),(a/b,x/y),(a-b,x-y)]:
                    self.assertTrue(z.lo<=w<=z.hi)
        self.reject(a.__truediv__,a)
        root=I(2).sqrt()
        self.assertTrue(root.lo**2<=2<=root.hi**2)

    def test_region(self):
        ranks={'local':0,'undetermined':1,'nonlocal':2}
        last=[0]*100
        for i in range(1,101):
            a=F(i,100)
            hi=0
            for j in range(1,101):
                b=F(j,100)
                v=ranks[region.classify(a,b)]
                self.assertEqual(v,ranks[region.classify(b,a)])
                self.assertTrue(hi<=v and last[j-1]<=v)
                hi=last[j-1]=v
        self.assertEqual(region.classify(1/region.C,1),'local')
        self.assertEqual(region.classify('0.624395630124',1),'nonlocal')
        self.assertEqual(region.classify('.769','.769'),'local')
        self.assertEqual(region.classify('.8','.8'),'nonlocal')
        self.assertEqual(region.classify('.79','.79'),'undetermined')

if __name__=='__main__':unittest.main(verbosity=2)
