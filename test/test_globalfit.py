#!/usr/bin/env python3
"""Self-check for the global/individual comparison and jackknife validation.

Runs a real Meiboom global fit on the bundled fast-exchange synthetic data,
then checks the invariants of compareModelsAIC() and jackknifeGlobal().

Run directly: `python3 test/test_globalfit.py` (asserts, no framework).
Requires numpy/scipy/matplotlib (same deps as the fitting code).
"""
import contextlib
import io
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from cpmg.cpmg import DispersionCurve, Residue
from cpmg.model_2state import CPMG_model


def _build_fitted_model(model='Meiboom', edit=lambda dataset: None):
    """Load the bundled fast synthetic data, apply edit(dataset), run a global fit."""
    m = CPMG_model()
    m.verbose = False
    m.dataset.addField(os.path.join(HERE, 'fast', 'in', 'fast-synth-60.dat'))
    m.dataset.addField(os.path.join(HERE, 'fast', 'in', 'fast-synth-90.dat'))
    m.dataset.exchange = 'fast'
    m.model = model
    edit(m.dataset)
    m.initGuessAll()   # grid-search starting point (what a real run does)
    m.init_R2_0()
    m.fit()
    return m


def test_per_residue_partition():
    """Per-residue global/individual chi2 must sum to the totals."""
    m = _build_fitted_model()
    cmp = m.compareModelsAIC()

    g_sum = sum(d['chi2_global'] for d in cmp['per_residue'])
    i_sum = sum(d['chi2'] for d in cmp['per_residue'])
    assert math.isclose(g_sum, cmp['global']['chi2'], rel_tol=1e-6), \
        'per-residue global chi2 must sum to the global total'
    assert math.isclose(i_sum, cmp['individual']['chi2'], rel_tol=1e-6), \
        'per-residue individual chi2 must sum to the individual total'

    # A residue always fits at least as well with its own exchange rate.
    for d in cmp['per_residue']:
        assert d['chi2'] <= d['chi2_global'] + 1e-6, \
            'individual chi2 cannot exceed global chi2 for a residue'
        assert d['preferred'] in ('global', 'individual')
        assert d['k_indiv'] - d['k_global'] == 1  # Meiboom shares one param (kex)

    n_glob = sum(1 for d in cmp['per_residue'] if d['preferred'] == 'global')
    assert cmp['n_pref_global'] == n_glob
    assert cmp['n_pref_individual'] == len(cmp['per_residue']) - n_glob


def test_global_stats_restored():
    """compareModelsAIC and jackknife must not corrupt the global fit stats."""
    m = _build_fitted_model()
    n_points = sum(len(dsp.R2exp) for r in m.dataset.rsds if r.active
                   for dsp in r.dspCurves)
    chi2_ref, nvar_ref, npar_ref = m.chi2, m.nvar, m.npar

    m.compareModelsAIC()
    assert m.nvar == nvar_ref == n_points, 'nvar clobbered by compareModelsAIC'
    assert m.npar == npar_ref, 'npar clobbered by compareModelsAIC'
    assert math.isclose(m.chi2, chi2_ref, rel_tol=1e-9), 'chi2 clobbered'

    m.jackknifeGlobal()
    assert m.nvar == nvar_ref, 'nvar clobbered by jackknifeGlobal'
    assert m.npar == npar_ref, 'npar clobbered by jackknifeGlobal'
    assert math.isclose(m.chi2, chi2_ref, rel_tol=1e-9), 'chi2 clobbered by jackknife'


def test_zkex_uses_leave_one_out_reference():
    """z(kex) must reference the leave-one-out kex (unbiased), not the full
    global kex, and the jackknife must reuse those same refits (shared cache)."""
    m = _build_fitted_model()
    cmp = m.compareModelsAIC()

    # The z-reference for each residue is the kex fit from the OTHER residues,
    # which is exactly what the jackknife reports as kex_drop.
    jk = m.jackknifeGlobal()
    kdrop = {d['label']: d['kex_drop'] for d in jk['per_residue']}
    for d in cmp['per_residue']:
        assert 'kex_ref' in d
        assert math.isclose(d['kex_ref'], kdrop[d['label']], rel_tol=1e-9), \
            'z(kex) reference must equal the leave-one-out (jackknife) kex'
        # The reference must NOT be the full global kex (that is the biased one).
        assert not math.isclose(d['kex_ref'], d['kex_global'], rel_tol=1e-12), \
            'leave-one-out reference should differ from the full global kex'


def test_jackknife():
    """Jackknife returns one entry per residue with consistent deltas."""
    m = _build_fitted_model()
    n_active = sum(1 for r in m.dataset.rsds if r.active)
    jk = m.jackknifeGlobal()

    assert jk is not None and jk['n'] == n_active
    assert len(jk['per_residue']) == n_active
    assert jk['se'] >= 0.0
    assert math.isfinite(jk['kex_full']) and jk['kex_full'] > 0.0
    for d in jk['per_residue']:
        assert math.isclose(d['delta_kex'], jk['kex_full'] - d['kex_drop'], rel_tol=1e-9)

    # kex is unchanged by running the jackknife (state fully restored).
    assert math.isclose(m.kex, jk['kex_full'], rel_tol=1e-9)


def test_jackknife_needs_two_residues():
    """Jackknife is undefined with fewer than 2 active residues."""
    m = _build_fitted_model()
    active = [r for r in m.dataset.rsds if r.active]
    for r in active[1:]:
        r.active = False
    assert m.jackknifeGlobal() is None


def _keep_points(residue, n):
    """Keep only the first n points of each curve of the residue."""
    for dsp in residue.dspCurves:
        dsp.v, dsp.R2exp, dsp.R2stddev = dsp.v[:n], dsp.R2exp[:n], dsp.R2stddev[:n]


def test_fit_does_not_depend_on_row_order():
    """Rows listed from high to low nu_CPMG must reach the same minimum."""
    def reverse_rows(dataset):
        for r in dataset.rsds:
            for dsp in r.dspCurves:
                for column in (dsp.v, dsp.R2exp, dsp.R2stddev):
                    column.reverse()

    m = _build_fitted_model('Matrix')
    rev = _build_fitted_model('Matrix', reverse_rows)
    assert math.isclose(rev.chi2, m.chi2, rel_tol=1e-6), (rev.chi2, m.chi2)
    assert math.isclose(rev.kAB + rev.kBA, m.kAB + m.kBA, rel_tol=1e-3)


def test_starved_residue_does_not_abort_comparison():
    """A residue the global fit can use but that cannot be fitted alone."""
    m = _build_fitted_model('Matrix', lambda ds: _keep_points(ds.rsds[0], 2))
    kex = m.kAB + m.kBA
    cmp = m.compareModelsAIC()
    starved, others = cmp['per_residue'][0], cmp['per_residue'][1:]
    assert starved['n'] == 4 and starved['k_indiv'] == 5
    assert not math.isfinite(starved['chi2']) and math.isnan(starved['kex'])
    assert starved['preferred'] == cmp['preferred'] == 'global'
    assert cmp['weight_global'] == 1.0 and cmp['weight_individual'] == 0.0
    assert all(math.isfinite(d['chi2']) and math.isfinite(d['kex']) for d in others)
    assert m.kAB + m.kBA == kex


def test_jackknife_undefined_when_a_drop_leaves_too_few_points():
    def two_residues(dataset):
        for r in dataset.rsds[2:]:
            r.active = False
        _keep_points(dataset.rsds[1], 2)

    m = _build_fitted_model('Matrix', two_residues)
    before = (m.kAB, m.kBA, m.chi2, m.npar)
    assert m.jackknifeGlobal() is None
    assert (m.kAB, m.kBA, m.npar) == (before[0], before[1], before[3])
    assert math.isclose(m.chi2, before[2], rel_tol=1e-9)


def _one_curve(n):
    def edit(dataset):
        for r in dataset.rsds[1:]:
            r.active = False
        del dataset.rsds[0].dspCurves[1:]
        _keep_points(dataset.rsds[0], n)
    return edit


def test_comparison_uses_aic_when_no_aicc_is_defined():
    """n - k - 1 <= 0 for both models: weights come from AIC, not inf - inf."""
    cmp = _build_fitted_model('Meiboom', _one_curve(4)).compareModelsAIC()
    assert cmp['global']['aicc'] == cmp['individual']['aicc'] == float('inf')
    assert math.isclose(cmp['weight_global'], 0.5, abs_tol=1e-6), cmp['weight_global']
    assert math.isclose(cmp['weight_individual'], 0.5, abs_tol=1e-6)


def test_single_residue_is_never_preferred_individual():
    """With one residue both models are the same fit; rounding must not decide."""
    m = _build_fitted_model('Meiboom', _one_curve(11))
    m.kex *= 1.001   # global solution a hair above the individual refit
    cmp = m.compareModelsAIC()
    assert cmp['individual']['chi2'] < cmp['global']['chi2']
    assert cmp['preferred'] == 'global'


def test_excluded_residue_is_converted_to_phi():
    """toMeiboom() must not leave an excluded residue's csd (ppm) labelled phi."""
    def exclude_first(dataset):
        dataset.rsds[0].active = False

    m = _build_fitted_model('Matrix', exclude_first)
    r = m.dataset.rsds[0]
    csd, curves = r.dd, [d['r2_clc'] for d in m.reportAllValues()[0]]
    m.toMeiboom()
    pB = m.kAB / (m.kAB + m.kBA)
    records = m.reportAllValues()[0]
    assert math.isclose(records[0]['phi'], pB * (1.0 - pB) * csd ** 2, rel_tol=1e-12)
    assert [d['r2_clc'] for d in records] == curves


NU = [50., 100., 200., 300., 400., 500., 600., 700., 800., 900., 1000.]


def _synthetic(model, kexs, pB, csds, seed=1, noise=0.02):
    """Two-field data from the exact Matrix model: one residue per (kex, csd)."""
    rng = np.random.default_rng(seed)
    m = CPMG_model()
    m.model, m.dataset.exchange = model, 'slow'
    m.dataset.fields, m.dataset.tcps = [60., 90.], [0.04, 0.04]
    for i, (kex, csd) in enumerate(zip(kexs, csds)):
        r = Residue()
        r.label = 'R%d' % i
        for k, field in enumerate(m.dataset.fields):
            dsp = DispersionCurve()
            dsp.field, dsp.tcp, dsp.dataset, dsp.v = field, 0.04, k, list(NU)
            ideal = [m.R2_clc_matrix(pB * kex, (1 - pB) * kex, csd * 2 * np.pi * field, 20., v, 0.04)
                     for v in NU]
            dsp.R2stddev = [noise * y for y in ideal]
            dsp.R2exp = [y + s * rng.standard_normal() for y, s in zip(ideal, dsp.R2stddev)]
            r.dspCurves.append(dsp)
        m.dataset.rsds.append(r)
    return m


def _guess_and_fit(m):
    """Fit from the grid guess; return what was written to stderr."""
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        m.initGuessAll()
        m.init_R2_0()
        m.fit()
    return err.getvalue()


def test_fit_leaves_a_wrong_local_minimum():
    """Used to end silently at kex ~100 with chi2/dof ~39 (London) and ~6 (Matrix)."""
    m = _synthetic('London', [1000.] * 3, 0.1, [2., 3., 4.])
    _guess_and_fit(m)
    assert m.chi2 / m.dof < 2, m.chi2 / m.dof
    assert abs(m.kAB + m.kBA - 1000.) < 100., m.kAB + m.kBA

    m = _synthetic('Matrix', [700.], 0.06, [2.5])
    _guess_and_fit(m)
    assert m.chi2 / m.dof < 2, m.chi2 / m.dof
    assert abs(m.kAB + m.kBA - 700.) < 150., m.kAB + m.kBA


def test_london_overflow_during_the_fit_is_not_fatal():
    """A trial step to a huge negative rate used to raise LinAlgError."""
    for seed in range(4):
        m = _synthetic('London', [6000.] * 3, 0.03, [.5, .8, 1.2], seed=seed)
        _guess_and_fit(m)
        assert math.isfinite(m.chi2) and m.chi2 / m.dof < 2, (seed, m.chi2)
        assert m.kAB > 0 and m.kBA > 0, (seed, m.kAB, m.kBA)


def test_london_fit_from_zero_csd():
    """csd = 0 is a stationary point of chi2; an explicit start there must not diverge."""
    m = CPMG_model()
    for field in (60, 90):
        m.dataset.addField(os.path.join(HERE, 'slow', 'in', 'slow-synth-%d.dat' % field))
    m.dataset.exchange, m.model = 'slow', 'London'
    m.kAB, m.kBA = 20., 980.
    m.init_dd(0.)
    m.init_R2_0()
    m.fit()
    assert m.chi2 / m.dof < 2, m.chi2 / m.dof
    assert abs(m.kAB + m.kBA - 1069.81) < 1., m.kAB + m.kBA


def test_poor_fit_warns_on_stderr():
    m = _synthetic('Matrix', [1000., 1000., 1000., 2500.], 0.1, [2., 2.5, 3., 3.5], noise=0.01)
    lines = _guess_and_fit(m).splitlines()
    assert len([ln for ln in lines if ln.startswith('Warning: poor fit (chi2/dof=')]) == 1, lines

    m = _synthetic('Matrix', [1000.] * 4, 0.1, [2., 2.5, 3., 3.5], noise=0.01)
    assert 'poor' not in _guess_and_fit(m)


def test_influential_flag_finds_outliers_only():
    def flagged(kexs):
        m = _synthetic('Matrix', kexs, 0.1, [2., 2.5, 3., 3.5, 2.2, 2.8], noise=0.01)
        with contextlib.redirect_stderr(io.StringIO()):
            _guess_and_fit(m)
            jk = m.jackknifeGlobal()
        assert all(type(d['influential']) is bool for d in jk['per_residue'])
        return [d['label'] for d in jk['per_residue'] if d['influential']]

    assert flagged([1000.] * 6) == []
    assert flagged([1000.] * 5 + [2500.]) == ['R5']


def test_chi2_after_fit_is_the_value_at_the_solution():
    """leastsq may end on a rejected trial step; chi2 used to be that step's value."""
    for model, kex, csds in (('Meiboom', 300., [.3, .5]), ('Matrix', 8000., [1., 2.]),
                             ('London', 6000., [.5, .8])):
        for seed in range(6):
            m = _synthetic(model, [kex] * 2, .05, csds, seed=seed)
            _keep_points(m.dataset.rsds[1], 3)
            _guess_and_fit(m)
            chi2 = m.chi2
            residuals = m.errFunc(m._build_p0_current())
            assert chi2 == float(np.dot(residuals, residuals)), (model, seed, chi2, m.chi2)


def test_excluded_residue_is_marked():
    def exclude_first(dataset):
        dataset.rsds[0].active = False

    m = _build_fitted_model('Meiboom', exclude_first)
    first, *others = m.reportAllValues()
    assert all(rec['excluded'] is True for rec in first)
    assert all('excluded' not in rec for records in others for rec in records)


if __name__ == '__main__':
    test_per_residue_partition()
    test_global_stats_restored()
    test_zkex_uses_leave_one_out_reference()
    test_jackknife()
    test_jackknife_needs_two_residues()
    test_fit_does_not_depend_on_row_order()
    test_starved_residue_does_not_abort_comparison()
    test_jackknife_undefined_when_a_drop_leaves_too_few_points()
    test_comparison_uses_aic_when_no_aicc_is_defined()
    test_single_residue_is_never_preferred_individual()
    test_excluded_residue_is_converted_to_phi()
    test_fit_leaves_a_wrong_local_minimum()
    test_london_overflow_during_the_fit_is_not_fatal()
    test_london_fit_from_zero_csd()
    test_poor_fit_warns_on_stderr()
    test_influential_flag_finds_outliers_only()
    test_chi2_after_fit_is_the_value_at_the_solution()
    test_excluded_residue_is_marked()
    print('test_globalfit: OK')
