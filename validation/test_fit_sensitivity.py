"""Tests for the optional statistical comparison, separate from the application."""
import csv
import json
import math
import unittest
from decimal import Decimal as D,localcontext
from pathlib import Path

import numpy as np

from exact_bulk_moments import decimal_pi,decimal_sincos
from fit_sensitivity import shifted,gradient,decorate,regression,evaluate
from fit_compatibility import absolute_fit

ROOT=Path(__file__).resolve().parent
DATA=ROOT/'fit-sensitivity'
MU=json.loads((DATA/'exact-moments.json').read_text())['runs'][-1]['moments'][:16]
C=json.loads((DATA/'compatibility.json').read_text())['calibrated']


class StatisticalComparisonTests(unittest.TestCase):
    def test_high_precision_roots_and_pi(self):
        with localcontext() as ctx:
            ctx.prec=70
            pi=decimal_pi(65)
            self.assertLess(abs(pi-D('3.1415926535897932384626433832795028841971693993751058209749445923078164')),D('1e-65'))
            for k in range(7):
                s,c=decimal_sincos(2*pi*k/7,65)
                self.assertLess(abs(s*s+c*c-1),D('1e-64'))

    def test_moments_analytic_first_two(self):
        self.assertEqual(D(MU[0]),D(1));self.assertEqual(D(MU[1]),D('3.5'));self.assertEqual(D(MU[2]),D('15.75'))

    def test_precision_and_independent_float64_recurrence(self):
        x=json.loads((DATA/'exact-moments.json').read_text())
        self.assertLess(float(x['relative_difference_50_vs_80']),1e-45)
        with (ROOT/'results/local-moments.csv').open() as f:
            rows=[r for r in csv.DictReader(f) if r['center']=='vertex' and r['layers']=='8']
        for i,mu in enumerate(MU):self.assertLess(abs(float(mu)-float(rows[i]['raw_moment']))/max(1,abs(float(mu))),2e-14)
        h,F=shifted(MU,9.1984)
        for i,v in enumerate(h):self.assertLess(abs(v-float(rows[i]['shifted_moment'])),2e-14)

    def test_error_gradient_matches_finite_difference(self):
        h,F=shifted(MU,9.1984);G=gradient(h,F)
        for j in [1,4,9,15]:
            with localcontext() as ctx:
                ctx.prec=85;step=D('1e-13');delta=step*D('9.1984')**j
                a=list(MU);b=list(MU);a[j]=str(D(MU[j])+delta);b[j]=str(D(MU[j])-delta)
                _,fa=shifted(a,9.1984);_,fb=shifted(b,9.1984)
            measured=(fa-fb)/(2e-13)
            self.assertTrue(np.allclose(measured,G[:,j],rtol=2e-4,atol=.003))

    def test_equal_weight_baseline_agrees_with_previous_replay(self):
        h,F=shifted(MU,9.1984);r=decorate(regression(F,np.eye(8)),9.1984)
        self.assertAlmostEqual(r['omega'],.7899231430681364,places=11)
        self.assertAlmostEqual(r['omega_ci99_half'],.00411337342672987,places=11)

    def test_absolute_error_scale_changes_interval_only(self):
        a=absolute_fit(MU,9.1984,C['p'],C['alpha'],C['raw_error_scale'])
        b=absolute_fit(MU,9.1984,C['p'],C['alpha'],2*C['raw_error_scale'])
        self.assertEqual(a['omega'],b['omega'])
        self.assertAlmostEqual(b['omega_ci99_half'],2*a['omega_ci99_half'],places=12)

    def test_conditional_match_is_recomputed(self):
        r=absolute_fit(MU,9.1984,C['p'],C['alpha'],C['raw_error_scale'])
        self.assertLess(abs(r['gap_over_E0']-.0687),.00005)
        self.assertLess(abs(r['gap_ratio_ci99_half']-.0007),.00005)
        self.assertLess(abs(r['omega']-.795),.0005)
        self.assertLess(abs(r['omega_ci99_half']-.004),.0005)
        self.assertAlmostEqual(r['omega']**2,r['gap_energy'],places=13)

    def test_residual_interval_does_not_claim_calibrated_absolute_match(self):
        r=evaluate(MU,9.1984,C['p'],C['alpha'])
        self.assertAlmostEqual(r['omega'],C['omega'],places=11)
        self.assertGreater(r['omega_ci99_half'],.007)
        self.assertFalse(r['matches_printed_values'])

    def test_rounded_compatible_parameters_match_all_printed_values(self):
        r=absolute_fit(MU,9.1984,.55,-2,2.65e-7)
        for key,target,tolerance in [('gap_over_E0',.0687,.00005),('gap_ratio_ci99_half',.0007,.00005),('omega',.795,.0005),('omega_ci99_half',.004,.0005)]:
            self.assertLess(abs(r[key]-target),tolerance)


if __name__=='__main__':unittest.main()
