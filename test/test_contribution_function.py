"""Public spherical workflow integration test (performs stellar synthesis)."""
import numpy as np
import pytest
from pysme.contribution_function import contribution_function
from pysme.sme_synth import SME_DLL


def check_spherical_workflow(sme, monkeypatch):
    """Shared assertions for the CI fixture and external frozen-model regression."""
    method_before = sme.atmo.method
    called=[]
    original=SME_DLL._GetLineDepressionContributionfunction
    def capture(self,*args,**kwargs):
        result=original(self,*args,**kwargs); called.append(result);return result
    monkeypatch.setattr(SME_DLL,'_GetLineDepressionContributionfunction',capture)
    result=contribution_function(sme,kind='line_depression')[0]
    assert called
    np.testing.assert_allclose(result['contributions'],result['L']+result['Q']+result['N'])
    meta=result['native_metadata']
    np.testing.assert_allclose(meta[...,0],result['continuum_intensity'],rtol=1e-6,atol=1e-8)
    np.testing.assert_allclose(meta[...,1],result['intensity'],rtol=1e-6,atol=1e-8)
    np.testing.assert_allclose(result['contributions'].sum(-1)+result['boundary'],meta[...,0]-meta[...,1],rtol=1e-6,atol=1e-8)
    assert result['contributions'].shape[-1]==len(result['depth_edges'])-1
    assert sme.atmo.method == method_before  # Preparation used a private copy.
    emission=contribution_function(sme,kind='intensity')[0]
    np.testing.assert_allclose(emission['contributions'].sum(-1)+emission['boundary'],emission['native_metadata'][...,1],rtol=1e-10)
    # Disc-integrated form uses the weights of PySME's own flux integration
    from pysme.synthesize import Synthesizer
    w = Synthesizer.mu_area_weights(sme.mu)
    np.testing.assert_allclose(result['area_weights'], w)
    np.testing.assert_allclose(w.sum(), 1.0)
    flux_c = Synthesizer._integrate_mu_areas(sme.mu, result['continuum_intensity'].T)
    flux_f = Synthesizer._integrate_mu_areas(sme.mu, result['intensity'].T)
    np.testing.assert_allclose(
        result['flux_contributions'].sum(-1) + result['flux_boundary'],
        flux_c - flux_f, rtol=1e-6, atol=1e-8)
    assert result['log_tau_edges'].shape == result['depth_edges'].shape
    np.testing.assert_allclose(
        result['flux_per_dex'] * np.abs(np.diff(result['log_tau_edges'])),
        result['flux_contributions'])
    np.testing.assert_allclose(
        emission['flux_contributions'].sum(-1) + emission['flux_boundary'],
        Synthesizer._integrate_mu_areas(sme.mu, emission['intensity'].T), rtol=1e-8)
    return result, emission


def test_spherical_public_workflow(sme_2segments, monkeypatch, linked_cfld):
    sme=sme_2segments
    sme.teff=4000; sme.logg=1; sme.vmic=2
    sme.atmo.source='marcs2012s_t2.0.sav'; sme.atmo.geom='SPH'
    sme.wave=[np.linspace(6554.,6555.,5)]
    sme.wran=[[6554.,6555.]]; sme.mu=[1.,.7]
    check_spherical_workflow(sme, monkeypatch)


def test_mu_area_weights_order_and_sum():
    from pysme.synthesize import Synthesizer
    mu = np.array([1., .3, .7, .1])
    w = Synthesizer.mu_area_weights(mu)
    assert np.isclose(w.sum(), 1.0) and np.all(w > 0)
    # r^2 = 1 - mu^2 = 0, .91, .51, .99 -> annulus edges^2 = .255, .71, .95 (limb at 1):
    # centre .255, mu=.7 -> .455, mu=.3 -> .24, mu=.1 -> .05, returned in the input order
    np.testing.assert_allclose(w, [.255, .24, .455, .05])
    np.testing.assert_allclose(Synthesizer.mu_area_weights(mu[::-1]), w[::-1])
    assert np.isclose(Synthesizer.mu_area_weights([1.])[0], 1.0)


def test_spherical_tau_depth_is_rejected_early(sme_2segments):
    sme = sme_2segments
    sme.teff = 4000; sme.logg = 1; sme.vmic = 2
    sme.atmo.source = 'marcs2012s_t2.0.sav'; sme.atmo.geom = 'SPH'
    sme.atmo.depth = 'TAU'
    sme.wave = [np.linspace(6554., 6555., 5)]
    sme.wran = [[6554., 6555.]]; sme.mu = [1., .7]
    with pytest.raises(NotImplementedError, match='RHOX'):
        contribution_function(sme, kind='line_depression')
