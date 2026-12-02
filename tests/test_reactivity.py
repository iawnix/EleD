"""Analytical signs, conventions, provenance and charge-state failure behavior."""
from copy import deepcopy
from dataclasses import replace
from unittest.mock import patch

import numpy as np
import pytest
from rdkit import Chem

from eled import (XTBOptions, XTBResults, XTBRunError, CalcReactivityDescriptors,
                  RunReactivity, ChargeStateCalculationError)
from eled.input import _input_metadata,_xyz_from_mol
from eled.options import _validate_calculation_settings
from eled.backends.native import HARTREE_TO_EV


def states(ip=10.,ea=2.):
    mol=Chem.AddHs(Chem.MolFromSmiles('O'));conf=Chem.Conformer(3);conf.Set3D(True)
    for i,xyz in enumerate(((0,0,0),(1,0,0),(0,1,0))):conf.SetAtomPosition(i,xyz)
    mol.AddConformer(conf)
    results=[]
    for charge,spin,ne,energy,q,occ in [
        (0,0,8,-10.,(-.6,.3,.3),(2,2,2,2,0)),
        (1,1,7,-10.+ip/HARTREE_TO_EV,(-.3,.65,.65),(2,2,2,1,0)),
        (-1,1,9,-10.-ea/HARTREE_TO_EV,(-.8,-.1,-.1),(2,2,2,2,1))]:
        meta=_input_metadata(mol,-1,charge,spin,_xyz_from_mol(mol,-1))
        meta.update(engine={'sha256':'same-engine'},parameter_file={'sha256':'same-parameters'},
                    calculation_settings=_validate_calculation_settings(electronicTemperature=0.),calculation_status='success')
        results.append(XTBResults('GFN2-xTB',None,energy,None,5,ne,spin,
            orbitalEnergiesEV=(-10.,-8.,-6.,-4.,1.),orbitalOccupancies=occ,atomicCharges=q,metadata=meta))
    return mol,results


def test_vertical_formulas_fukui_signs_and_fragment_conservation():
    mol,r=states(); report=CalcReactivityDescriptors(mol,*r,fragments={'O':[0],'H':[1,2]})
    assert report['values']==pytest.approx({'ip_v_ev':10.,'ea_v_ev':2.,
        'mu_ev':-6.,'chi_ev':6.,'eta_ev':4.,
        's_1ev':.125,'omega_ev':4.5,
        'omega_minus_ev':8.,'omega_plus_ev':2.})
    assert report['values']['omega_minus_ev'] - report['values']['omega_plus_ev'] == pytest.approx(report['values']['chi_ev'])
    np.testing.assert_allclose([a['f_plus'] for a in report['atoms']],[.2,.4,.4])
    np.testing.assert_allclose([a['f_minus'] for a in report['atoms']],[.3,.35,.35])
    np.testing.assert_allclose([a['dual'] for a in report['atoms']],[-.1,.05,.05])
    np.testing.assert_allclose([a['omega_minus_loc_ev'] for a in report['atoms']],[2.4,2.8,2.8])
    np.testing.assert_allclose([a['omega_plus_loc_ev'] for a in report['atoms']],[.4,.8,.8])
    np.testing.assert_allclose([a['delta_omega_loc_ev'] for a in report['atoms']],[-2.0,-2.0,-2.0])
    np.testing.assert_allclose([a['s2_loc_1ev2'] for a in report['atoms']],[-0.1/64.,0.05/64.,0.05/64.])
    assert sum(a['delta_omega_loc_ev'] for a in report['atoms']) == pytest.approx(report['values']['mu_ev'])
    assert sum(a['s2_loc_1ev2'] for a in report['atoms']) == pytest.approx(0.0)
    assert sum(v['f_plus'] for v in report['fragments'].values())==pytest.approx(1)
    assert sum(v['dual'] for v in report['fragments'].values())==pytest.approx(0)
    assert report['quality']['spin_states_verified_as_ground_states'] is False


def test_named_reaction_sites_share_the_atom_selection_schema():
    mol, results = states()
    report = CalcReactivityDescriptors(
        mol, *results, reactionSites={'carbon_site': [0], 'hydrogen_sites': [1, 2]})
    assert report['reaction_sites']['carbon_site']['atom_indices'] == [0]
    assert report['reaction_sites']['hydrogen_sites']['f_plus'] == pytest.approx(.8)
    assert report['reaction_sites']['hydrogen_sites']['dual'] == pytest.approx(.1)


def test_negative_ea_is_retained_and_nonpositive_hardness_not_divided():
    mol,r=states(ea=-2.);report=CalcReactivityDescriptors(mol,*r)
    assert report['values']['ea_v_ev']==pytest.approx(-2.)
    assert 'negative_vertical_ea' in {f['code'] for f in report['quality']['flags']}
    mol,r=states(ip=2.,ea=4.);report=CalcReactivityDescriptors(mol,*r)
    assert report['values']['eta_ev']==pytest.approx(-1)
    assert report['values']['s_1ev'] is None
    assert report['values']['omega_ev'] is None
    assert report['values']['omega_minus_ev'] is None
    assert report['values']['omega_plus_ev'] is None
    assert all(a['omega_minus_loc_ev'] is None and a['omega_plus_loc_ev'] is None
               and a['delta_omega_loc_ev'] is None and a['s2_loc_1ev2'] is None
               for a in report['atoms'])


@pytest.mark.parametrize('damage',['geometry','charge','method','engine','parameters','settings','electron','conservation'])
def test_mixed_or_invalid_charge_states_are_rejected(damage):
    mol,r=states(); meta=deepcopy(r[1].metadata)
    if damage=='geometry': meta['geometry_sha256']='different'
    elif damage=='charge':meta['charge']=2
    elif damage=='engine':meta['engine']['sha256']='different'
    elif damage=='parameters':meta['parameter_file']['sha256']='different'
    elif damage=='settings':meta['calculation_settings']['accuracy']=.1
    r[1]=replace(r[1],metadata=meta)
    if damage=='method':r[1]=replace(r[1],method='GFN1-xTB')
    if damage=='electron':r[1]=replace(r[1],numElectrons=8)
    if damage=='conservation':r[1]=replace(r[1],atomicCharges=(0.,0.,0.))
    with pytest.raises(ValueError):CalcReactivityDescriptors(mol,*r)


@pytest.mark.parametrize('state', [0, 1, 2])
@pytest.mark.parametrize('field', ['charge', 'uhf'])
@pytest.mark.parametrize('missing', [True, False])
def test_charge_states_require_explicit_charge_and_spin(state, field, missing):
    mol, results = states()
    metadata = dict(results[state].metadata)
    if missing:
        del metadata[field]
    else:
        metadata[field] = None
    results[state] = replace(results[state], metadata=metadata)
    with pytest.raises(ValueError, match='charge/spin provenance'):
        CalcReactivityDescriptors(mol, *results)


def test_failed_required_state_never_yields_partial_reactivity():
    mol,r=states()
    with patch('eled.reactivity._resolve_options',side_effect=lambda x:x), \
         patch('eled.reactivity.XTBCalculator.Calculate',side_effect=[r[0],XTBRunError('SCF failure')]) as calculate:
        report=RunReactivity(mol,returnErrors=True,initialization="independent")
    assert calculate.call_count==2
    assert report['states']['attached']['status']=='not_run'
    assert report['states']['reference']['energy_hartree']==-10.
    assert report['quality']['status']=='error'
    assert report['analysis_settings']['unpaired_electrons']=={'reference':0,'ionized':1,'attached':1}
    assert report['analysis_settings']['requested_options']['electronicTemperature']==300.
    assert all(v is None for v in report['values'].values())
    with patch('eled.reactivity._resolve_options',side_effect=lambda x:x), \
         patch('eled.reactivity.XTBCalculator.Calculate',side_effect=[r[0],XTBRunError('SCF failure')]):
        with pytest.raises(ChargeStateCalculationError) as error:RunReactivity(mol,initialization="independent")
    assert error.value.state=='ionized'


def test_different_valid_conformers_are_not_vertical_charge_states():
    mol,r=states()
    conf=Chem.Conformer(mol.GetConformer());conf.SetAtomPosition(1,(1.1,0.,0.))
    index=mol.AddConformer(conf,assignId=True)
    meta=deepcopy(r[1].metadata)
    meta.update(_input_metadata(mol,index,1,1,_xyz_from_mol(mol,index)))
    r[1]=replace(r[1],metadata=meta)
    with pytest.raises(ValueError,match='fixed geometry'):
        CalcReactivityDescriptors(mol,*r)


@pytest.mark.parametrize('change',[{'numUnpairedElectrons':3},
                                 {'metadata_status':'error'}])
def test_invalid_spin_or_failed_state_is_rejected(change):
    mol,r=states()
    if 'metadata_status' in change:
        r[1]=replace(r[1],metadata={**r[1].metadata,'calculation_status':change['metadata_status']})
    else:
        r[1]=replace(r[1],**change)
    with pytest.raises(ValueError): CalcReactivityDescriptors(mol,*r)


def test_open_shell_and_gfn0_policies_are_checked_before_engine_lookup():
    mol,r=states()
    with patch('eled.reactivity._resolve_options',side_effect=AssertionError('must not load')):
        with pytest.raises(ValueError,match='open-shell'):
            RunReactivity(mol,options=XTBOptions(charge=1,numUnpairedElectrons=1))
        with pytest.raises(ValueError,match='GFN1/2'):
            RunReactivity(mol,options=XTBOptions(method='gfn0'))
        with pytest.raises(ValueError,match='electron count'):
            RunReactivity(mol,ionizedUnpaired=0)
        with pytest.raises(ValueError,match='initialization'):
            RunReactivity(mol,initialization='auto')


def test_default_protocol_uses_300k_reference_copies_and_records_version():
    mol,r=states()
    r=[replace(v,metadata={**v.metadata,'calculation_settings':_validate_calculation_settings()}) for v in r]
    with patch('eled.reactivity._resolve_options',side_effect=lambda x:x), \
         patch('eled.reactivity._charge_state_results',return_value=iter(r)) as calculate:
        # A generator is required because early returns explicitly close it.
        calculate.return_value=(v for v in r)
        report=RunReactivity(mol)
    _,configs,interface,initialization=calculate.call_args.args
    assert all(v.electronicTemperature==300. for v in configs)
    assert initialization=='reference' and interface=='native'
    assert report['analysis_settings']['protocol_version']=='2.2'
    assert report['analysis_settings']['initialization']=='reference'


def test_charge_state_calculation_error_is_picklable():
    import pickle
    from eled import ChargeStateCalculationError
    err = ChargeStateCalculationError('cation', 'SCF failed', {'neutral': {'status': 'success'}})
    restored = pickle.loads(pickle.dumps(err))
    assert isinstance(restored, ChargeStateCalculationError)
    assert restored.state == 'cation'
    assert restored.cause == 'SCF failed'
    assert restored.states == {'neutral': {'status': 'success'}}
    assert 'cation' in str(restored)
