"""Interruptions, protocol isolation, transaction integrity and fatal errors."""
from dataclasses import replace
import json
import sqlite3
from unittest.mock import patch

import pytest
from rdkit import Chem

from eled import (XTBOptions, XTBResults, XTBDiskCache, ReactivityCheckpoint,
    ReactivityJob, RunReactivityBatch, XTBCacheError, XTBEnvironmentError,
    RunReactivity, ExportDescriptorReports)
from eled.reactivity import _empty_report, REACTIVITY_UNITS


def molecule(smi='O'):
    mol=Chem.AddHs(Chem.MolFromSmiles(smi))
    conf=Chem.Conformer(mol.GetNumAtoms());conf.Set3D(True)
    for i in range(mol.GetNumAtoms()):conf.SetAtomPosition(i,(i,i%2,.1*i))
    mol.AddConformer(conf)
    return mol


def report(failed=False):
    r=_empty_report(None,'xtb_scc',{k:{'status':'success'} for k in ('reference','ionized','attached')})
    r['quality']={'status':'error' if failed else 'ok','flags':[]}
    if failed:
        r['error']={'type':'ChargeStateCalculationError','state':'ionized','message':'SCF failed'}
        r['states']['ionized']['status']='error';r['states']['attached']['status']='not_run'
    else:r['values']={k:1. for k in REACTIVITY_UNITS}
    return r


@pytest.fixture
def environment(monkeypatch):
    import eled.reactivity_batch as batch
    monkeypatch.setattr(batch,'_resolve_options',lambda c:replace(c,xtbLibrary='/fake/libxtb.so'))
    monkeypatch.setattr(batch,'_engine_identity',lambda *a:{'sha256':'engine-v1','orbital_basis':True})
    monkeypatch.setattr(batch,'_parameter_file',lambda *a:{'sha256':'parameters-v1'})
    monkeypatch.setattr(batch,'_parameter_context',lambda :{})
    monkeypatch.setattr(batch,'_implementation_identity',lambda *a:{'sha256':'adapter-v1'})


def test_disk_cache_roundtrips_arrays_across_instances_and_rejects_corruption(tmp_path):
    path=tmp_path/'cache.sqlite'
    result=XTBResults('GFN2-xTB',None,-1.,2.,2,2,0,orbitalEnergiesEV=(-1.,1.),
        orbitalOccupancies=(2.,0.),overlapMatrix=((1.,0.),(0.,1.)),
        metadata={'calculation_status':'success','nested':{'value':1}})
    XTBDiskCache(path).Set('single',result)
    loaded=XTBDiskCache(path).Get('single')
    assert loaded==result and isinstance(loaded.overlapMatrix[0],tuple)
    loaded.metadata['nested']['value']=9
    assert XTBDiskCache(path).Get('single').metadata['nested']['value']==1
    with sqlite3.connect(path) as db:
        db.execute("UPDATE records SET payload='{}' WHERE key='single'")
    with pytest.raises(XTBCacheError,match='checksum'):XTBDiskCache(path).Get('single')


def test_cache_refuses_failed_nonfinite_and_unrelated_database(tmp_path):
    cache=XTBDiskCache(tmp_path/'cache.sqlite')
    with pytest.raises(ValueError):cache.Set('failed',report(True))
    bad=report();bad['values']['ip_v_ev']=float('nan')
    with pytest.raises(ValueError):cache.Set('bad',bad)
    assert len(cache)==0
    path=tmp_path/'unrelated.sqlite'
    with sqlite3.connect(path) as db:db.execute('CREATE TABLE keep_me (v TEXT)')
    with pytest.raises(XTBCacheError):XTBDiskCache(path)
    with sqlite3.connect(path) as db:assert db.execute('SELECT * FROM keep_me').fetchall()==[]


def test_interruption_commits_only_completed_rows_and_resumes(environment,tmp_path):
    jobs=[ReactivityJob('water',molecule()),ReactivityJob('ammonia',molecule('N'))]
    checkpoint=tmp_path/'checkpoint.sqlite'
    with patch('eled.reactivity_batch.RunReactivity',side_effect=[report(),KeyboardInterrupt]):
        with pytest.raises(KeyboardInterrupt):RunReactivityBatch(jobs,checkpoint=checkpoint)
    assert len(ReactivityCheckpoint(checkpoint).GetReports())==1
    with patch('eled.reactivity_batch.RunReactivity',return_value=report()) as calculate:
        rows=RunReactivityBatch(jobs,checkpoint=checkpoint)
    assert calculate.call_count==1
    assert [r['record_id'] for r in rows]==['water','ammonia']
    assert rows[0]['execution']['source']=='checkpoint'
    with patch('eled.reactivity_batch.RunReactivity',side_effect=AssertionError('recalculated')):
        RunReactivityBatch(jobs,checkpoint=checkpoint)
    with pytest.raises(XTBCacheError,match='differs'):
        RunReactivityBatch(jobs[::-1],checkpoint=checkpoint)
    with pytest.raises(XTBCacheError,match='differs'):
        RunReactivityBatch(jobs,checkpoint=checkpoint,initialization='independent')


def test_failure_history_is_preserved_and_only_explicitly_retried(environment,tmp_path):
    jobs=[ReactivityJob('water',molecule())];checkpoint=ReactivityCheckpoint(tmp_path/'checkpoint.sqlite')
    cache=XTBDiskCache(tmp_path/'cache.sqlite')
    with patch('eled.reactivity_batch.RunReactivity',return_value=report(True)):
        rows=RunReactivityBatch(jobs,checkpoint=checkpoint,cache=cache)
    assert rows[0]['error'] and len(cache)==0
    with patch('eled.reactivity_batch.RunReactivity',side_effect=AssertionError('retried')):
        assert RunReactivityBatch(jobs,checkpoint=checkpoint)[0]['error']
    with patch('eled.reactivity_batch.RunReactivity',return_value=report()) as calculate:
        rows=RunReactivityBatch(jobs,checkpoint=checkpoint,cache=cache,retryFailed=True)
    assert calculate.call_count==1 and len(cache)==1 and rows[0]['execution']['attempt']==2
    history=checkpoint.GetHistory('water')
    assert len(history)==2 and history[0]['report']['error'] and history[1]['report']['error'] is None


def test_cached_reports_are_independent_of_record_ids_and_export_execution(environment,tmp_path):
    cache=XTBDiskCache(tmp_path/'cache.sqlite')
    jobs=[ReactivityJob('a',molecule()),ReactivityJob('b',molecule())]
    with patch('eled.reactivity_batch.RunReactivity',return_value=report()) as calculate:
        rows=RunReactivityBatch(jobs,cache=cache)
    assert calculate.call_count==1 and rows[1]['execution']['source']=='cache'
    assert [r['record_id'] for r in rows]==['a','b']
    assert list(rows[0]['units'])==list(rows[1]['units'])
    rows[0]['values']['ip_v_ev']=100
    assert rows[1]['values']['ip_v_ev']==1
    path=ExportDescriptorReports(rows,tmp_path/'rows.csv')
    import csv
    exported=list(csv.DictReader(path.open()))
    assert json.loads(exported[1]['execution_json'])['source']=='cache'


@pytest.mark.parametrize('change',['temperature','accuracy','iterations','method','initialization',
                                  'geometry','spin','fragments','scheme','interface','engine','parameters','adapter'])
def test_protocol_changes_do_not_hit_old_cache(environment,tmp_path,monkeypatch,change):
    import eled.reactivity_batch as batch
    cache=XTBDiskCache(tmp_path/'cache.sqlite');job=ReactivityJob('a',molecule())
    kwargs={}
    with patch.object(batch,'RunReactivity',side_effect=lambda *a,**k:report()) as calculate:
        RunReactivityBatch([job],cache=cache)
        if change=='temperature':kwargs['options']=XTBOptions(electronicTemperature=0.)
        if change=='accuracy':kwargs['options']=XTBOptions(accuracy=.1)
        if change=='iterations':kwargs['options']=XTBOptions(maxIterations=300)
        if change=='method':kwargs['options']=XTBOptions(method='gfn1')
        if change=='initialization':kwargs['initialization']='independent'
        if change=='scheme':kwargs['populationScheme']='lowdin'
        if change=='interface':kwargs['interface']='compiled'
        if change=='geometry':job.mol.GetConformer().SetAtomPosition(1,(3.,2.,1.))
        if change=='spin':job=replace(job,ionizedUnpaired=3)
        if change=='fragments':job=replace(job,fragments={'oxygen':[0]})
        if change=='engine':monkeypatch.setattr(batch,'_engine_identity',lambda *a:{'sha256':'engine-v2','orbital_basis':True})
        if change=='parameters':monkeypatch.setattr(batch,'_parameter_file',lambda *a:{'sha256':'parameters-v2'})
        if change=='adapter':monkeypatch.setattr(batch,'_implementation_identity',lambda *a:{'sha256':'adapter-v2'})
        RunReactivityBatch([job],cache=cache,**kwargs)
    assert calculate.call_count==2 and len(cache)==2


def test_invalid_geometry_is_a_row_but_spin_configuration_is_fatal(environment):
    missing=Chem.AddHs(Chem.MolFromSmiles('O'))
    jobs=[ReactivityJob('missing',missing),ReactivityJob('parse-failed',None),ReactivityJob('empty',Chem.Mol())]
    with patch('eled.reactivity_batch.RunReactivity',side_effect=AssertionError('must not calculate')):
        rows=RunReactivityBatch(jobs)
        assert all(r['error']['stage']=='input' and all(v is None for v in r['values'].values()) for r in rows)
        with pytest.raises(ValueError,match='open-shell'):
            RunReactivityBatch([ReactivityJob('good',molecule()),ReactivityJob('radical',molecule('[CH3]'))])
        with pytest.raises(ValueError,match='unique'):
            RunReactivityBatch([ReactivityJob('same',molecule())]*2)


@pytest.mark.parametrize('error',[XTBEnvironmentError('allocation failed'),ImportError('bad extension'),
                                RuntimeError('unexpected failure')])
def test_runtime_failures_abort_without_recording_a_molecular_failure(environment,tmp_path,error):
    cp=ReactivityCheckpoint(tmp_path/'checkpoint.sqlite')
    with patch('eled.reactivity_batch.RunReactivity',side_effect=error):
        with pytest.raises(type(error)):RunReactivityBatch([ReactivityJob('a',molecule())],checkpoint=cp)
    assert cp.GetReports()==[]


def test_checkpoint_concurrent_writer_and_tampered_row_are_rejected(environment,tmp_path):
    cp=ReactivityCheckpoint(tmp_path/'checkpoint.sqlite');jobs=[ReactivityJob('a',molecule())]
    with cp._locked():
        with pytest.raises(XTBCacheError,match='writer'):RunReactivityBatch(jobs,checkpoint=cp.path)
    with patch('eled.reactivity_batch.RunReactivity',return_value=report()):RunReactivityBatch(jobs,checkpoint=cp)
    with sqlite3.connect(cp.path) as db:db.execute("UPDATE records SET payload='{}' WHERE namespace='rows'")
    with pytest.raises(XTBCacheError,match='checksum'):RunReactivityBatch(jobs,checkpoint=cp)


def test_single_reactivity_does_not_hide_runtime_errors():
    with patch('eled.reactivity._resolve_options',side_effect=lambda c:c), \
         patch('eled.reactivity.XTBCalculator.Calculate',side_effect=ImportError('broken runtime')):
        with pytest.raises(ImportError):RunReactivity(molecule(),returnErrors=True,initialization='independent')


def test_concurrent_disk_writes_are_complete(tmp_path):
    from concurrent.futures import ThreadPoolExecutor
    path=tmp_path/'concurrent.sqlite'
    def write(index):
        cache=XTBDiskCache(path)
        cache.Set(str(index),report())
        assert cache.Get(str(index))['error'] is None
    with ThreadPoolExecutor(max_workers=4) as executor:
        list(executor.map(write,range(12)))
    assert len(XTBDiskCache(path))==12


def test_checkpoint_write_error_aborts_and_keeps_prior_commit(environment,tmp_path):
    cp=ReactivityCheckpoint(tmp_path/'checkpoint.sqlite')
    jobs=[ReactivityJob('water',molecule()),ReactivityJob('ammonia',molecule('N'))]
    original=cp._save
    def save(identifier,*args):
        if identifier=='ammonia':raise sqlite3.OperationalError('disk full')
        original(identifier,*args)
    with patch.object(cp,'_save',save),patch('eled.reactivity_batch.RunReactivity',side_effect=lambda *a,**k:report()):
        with pytest.raises(sqlite3.OperationalError,match='disk full'):
            RunReactivityBatch(jobs,checkpoint=cp)
    assert [r['record_id'] for r in cp.GetReports()]==['water']


def test_reactivity_batch_handles_none_mol_with_selection_set(environment):
    from eled import NormalizeSelections
    mol = molecule()
    sel = NormalizeSelections(mol, {'atoms': {'all': [0, 1, 2]}, 'reactionSites': {'site': [0]}})
    rows = RunReactivityBatch([ReactivityJob('bad', None, fragments=sel, reactionSites=sel)])
    assert len(rows) == 1
    assert rows[0]['error']['stage'] == 'input'
    assert rows[0]['error']['type'] == 'ValueError'
