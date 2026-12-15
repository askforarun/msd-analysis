"""Regression tests for the editable Python workflows."""
import csv
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import MDAnalysis as mda
from MDAnalysis.coordinates.memory import MemoryReader
import numpy as np
import pytest
import analyze_msd as analysis
import fit_msd as saved
from msd_blocks import origin_msd
from msd_fitting import automatic_diffusion_fit

ROOT = Path(__file__).resolve().parent


@pytest.fixture
def configure(tmp_path, monkeypatch):
    xyz = np.random.default_rng(8).normal(0, .2, (41, 4, 3)).cumsum(axis=0)+50
    u = mda.Universe.empty(4)
    u.load_new(xyz, format=MemoryReader, dt=.1)
    top, traj = tmp_path/'top.pdb', tmp_path/'traj.dcd'
    top.touch(); traj.touch()
    for key, value in dict(TOPOLOGY=top, TRAJECTORY=traj, SELECTION='all', UNWRAP=False,
                           MAX_LAG_PS=None, ORIGIN_MODE='fixed',
                           MEMORY_LIMIT_GIB=None, OUTPUT_DIR=tmp_path/'results').items():
        monkeypatch.setattr(analysis,key,value)
    monkeypatch.setattr(analysis.mda,'Universe',lambda *a,**kw:u)
    return xyz.astype(np.float32).astype(float),u


@pytest.mark.parametrize('mode',['fixed','all'])
@pytest.mark.parametrize('last',[20,30,40])
def test_python_workflow_matches_direct_displacements(configure,monkeypatch,mode,last):
    xyz,_ = configure
    monkeypatch.setattr(analysis,'ORIGIN_MODE',mode)
    monkeypatch.setattr(analysis,'MAX_LAG_PS',last*.1)
    assert analysis.main()==0
    values=np.genfromtxt(analysis.OUTPUT_DIR/'msd.csv',delimiter=',',names=True)
    for k in range(last+1):
        count=41-last if mode=='fixed' else 41-k
        expected=np.mean(np.sum((xyz[k:k+count]-xyz[:count])**2,axis=2))
        assert values['msd_angstrom2'][k]==pytest.approx(expected,abs=2e-9)
        assert values['origins_per_atom'][k]==count
    report=json.loads((analysis.OUTPUT_DIR/'summary.json').read_text())
    assert report['frames']==41
    assert report['provenance']['raw_data_range']['last_time_ps']==pytest.approx(4.)
    assert 'fit' not in report
    assert report['provenance']['raw_data_range']['frame_stride']==1
    assert report['beyond_half_record']==(last>20)


def test_default_half_and_memory_cap(configure,monkeypatch,capsys):
    monkeypatch.setattr(analysis,'MEMORY_LIMIT_GIB',1e-12)
    with pytest.raises(SystemExit) as e: analysis.main()
    assert e.value.code==2
    assert not analysis.OUTPUT_DIR.exists()
    assert 'memory budget' in capsys.readouterr().err
    monkeypatch.setattr(analysis,'MEMORY_LIMIT_GIB',1e300)
    assert analysis.main()==0
    assert json.loads((analysis.OUTPUT_DIR/'summary.json').read_text())['max_lag_frames']==20


@pytest.mark.parametrize('problem',['missing_file','empty_selection','missing_box','uneven_times','beyond_span'])
def test_expected_input_errors_leave_no_folder(configure,monkeypatch,capsys,problem):
    _,u=configure
    if problem=='missing_file': Path(analysis.TOPOLOGY).unlink()
    elif problem=='empty_selection': monkeypatch.setattr(analysis,'SELECTION','index 999')
    elif problem=='missing_box': monkeypatch.setattr(analysis,'UNWRAP',True)
    elif problem=='beyond_span': monkeypatch.setattr(analysis,'MAX_LAG_PS',4.1)
    else:
        class UnevenReader(MemoryReader):
            def _read_next_timestep(self,ts=None):
                ts=super()._read_next_timestep(ts)
                if ts.frame==3: ts.time += .01
                return ts
        u.load_new(np.zeros((41,4,3)),format=UnevenReader,dt=.1)
    with pytest.raises(SystemExit) as e: analysis.main()
    assert e.value.code==2
    assert not analysis.OUTPUT_DIR.exists()
    assert 'error:' in capsys.readouterr().err


@pytest.mark.parametrize('error',[ValueError('unrelated failure'),mda.exceptions.NoDataError('unrelated failure')])
def test_unexpected_errors_are_not_hidden(configure,monkeypatch,error):
    def fail(*a,**kw): raise error
    monkeypatch.setattr(analysis.calculation,'origin_msd',fail)
    with pytest.raises(type(error),match='unrelated failure'): analysis.main()
    assert not analysis.OUTPUT_DIR.exists()


@pytest.mark.parametrize('method',['manual','auto'])
@pytest.mark.parametrize('power',[1.,.5])
def test_saved_curve_pass_or_withhold(tmp_path,monkeypatch,method,power):
    curve=tmp_path/'curve.csv';t=np.arange(1025,dtype=float)
    with curve.open('w') as stream:
        w=csv.writer(stream);w.writerow(['lag_ps','msd_angstrom2']);w.writerows(zip(t,6*t**power))
    for key,value in dict(CURVE=curve,OUTPUT_FILE=tmp_path/'fit.json',FIT_METHOD=method,
                           FIT_RANGE_PS=(20,500),MEMORY_LIMIT_GIB=None).items():
        monkeypatch.setattr(saved,key,value)
    assert saved.main()==(0 if power==1 else 1)
    result=json.loads(saved.OUTPUT_FILE.read_text())
    if power==1: assert result['fit']['D_cm2_per_s']==pytest.approx(1e-4)
    else: assert result['fit']['D_cm2_per_s'] is None


def test_trajectory_output_is_fitted_only_by_standalone_script(configure,monkeypatch,tmp_path):
    assert analysis.main()==0
    curve=analysis.OUTPUT_DIR/'msd.csv'
    monkeypatch.setattr(saved,'CURVE',curve)
    monkeypatch.setattr(saved,'OUTPUT_FILE',tmp_path/'fit.json')
    saved.main()
    values=np.genfromtxt(curve,delimiter=',',names=True)
    expected=automatic_diffusion_fit(values['lag_ps'],values['msd_angstrom2'])
    assert json.loads(saved.OUTPUT_FILE.read_text())['fit']==expected
    assert not (analysis.OUTPUT_DIR/'diffusion_fits.csv').exists()


def test_manual_overrun_preserves_msd_and_saves_reason(configure,monkeypatch,tmp_path,capsys):
    assert analysis.main()==0
    curve=analysis.OUTPUT_DIR/'msd.csv';before=curve.read_bytes()
    monkeypatch.setattr(saved,'CURVE',curve)
    monkeypatch.setattr(saved,'OUTPUT_FILE',tmp_path/'fit.json')
    monkeypatch.setattr(saved,'FIT_METHOD','manual')
    monkeypatch.setattr(saved,'FIT_RANGE_PS',(1,5))
    assert saved.main()==1
    assert 'beyond' in capsys.readouterr().err
    assert json.loads(saved.OUTPUT_FILE.read_text())['fit']['D_cm2_per_s'] is None
    assert curve.read_bytes()==before


def test_fitter_needs_no_mdanalysis():
    code="""
import builtins, runpy
original=builtins.__import__
def guarded(name,*a,**kw):
    if name.startswith('MDAnalysis'): raise AssertionError('MDAnalysis imported')
    return original(name,*a,**kw)
builtins.__import__=guarded
runpy.run_path('fit_msd.py',run_name='inspection')
"""
    run=subprocess.run([sys.executable,'-B','-c',code],cwd=ROOT,capture_output=True,text=True)
    assert run.returncode==0,run.stderr


def test_no_command_line_or_packaging_scaffolding():
    for name in ['analyze_msd.py','fit_msd.py','msd_blocks.py','msd_fitting.py']:
        assert 'argparse' not in (ROOT/name).read_text()
    assert not (ROOT/'pyproject.toml').exists()
    assert not (ROOT/'msd_interface.py').exists()


def test_trajectory_script_does_not_import_the_fitter():
    code="""
import builtins,runpy
original=builtins.__import__
def guarded(name,*a,**kw):
    if name=='msd_fitting': raise AssertionError('fitter imported')
    return original(name,*a,**kw)
builtins.__import__=guarded
runpy.run_path('analyze_msd.py',run_name='inspection')
"""
    run=subprocess.run([sys.executable,'-B','-c',code],cwd=ROOT,capture_output=True,text=True)
    assert run.returncode==0,run.stderr


@pytest.mark.parametrize("method", ["auto", "manual"])
@pytest.mark.parametrize("problem,message", [
    ("nan_msd", "MSD values must all be finite"),
    ("nan_lag", "lag values must all be finite"),
    ("negative_lag", "lag values must be nonnegative"),
    ("unordered_lags", "lag values must be strictly increasing"),
])
def test_bad_csv_data_is_an_input_error(tmp_path, monkeypatch, capsys, method, problem, message):
    lags = np.arange(1025, dtype=float)
    msd = 6 * lags
    if problem == "nan_msd":
        msd[10] = np.nan
    elif problem == "nan_lag":
        lags[10] = np.nan
    elif problem == "negative_lag":
        lags[0] = -1
    else:
        lags[10], lags[11] = lags[11], lags[10]
    curve = tmp_path / "invalid.csv"
    with curve.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["lag_ps", "msd_angstrom2"])
        writer.writerows(zip(lags, msd))
    output = tmp_path / "fit.json"
    monkeypatch.setattr(saved, "CURVE", curve)
    monkeypatch.setattr(saved, "OUTPUT_FILE", output)
    monkeypatch.setattr(saved, "FIT_METHOD", method)
    monkeypatch.setattr(saved, "FIT_RANGE_PS", (20, 500))
    with pytest.raises(SystemExit) as error:
        saved.main()
    assert error.value.code == 2
    stderr = capsys.readouterr().err
    assert message in stderr
    assert "Traceback" not in stderr
    assert not output.exists()
