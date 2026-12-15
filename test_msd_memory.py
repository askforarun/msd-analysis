"""Memory checks must refuse oversized work before numerical allocation."""
from pathlib import Path
import sys

import numpy as np
import pytest

import msd_memory


def test_fft_estimate_includes_padding_and_exceeds_coordinate_buffer():
    small = msd_memory.trajectory_memory_estimate(1000, 500, 500)
    large = msd_memory.trajectory_memory_estimate(1000000, 500, 500000)
    assert large['coordinate_buffer_bytes'] == 12_000_000_000
    assert large['estimated_peak_bytes'] > large['coordinate_buffer_bytes']
    assert large['estimated_peak_bytes'] > small['estimated_peak_bytes'] * 500
    assert large['fft_length'] >= 2 * 1000000 - 1
    shorter = msd_memory.trajectory_memory_estimate(1000, 500, 20)
    assert shorter['coordinate_buffer_bytes'] == small['coordinate_buffer_bytes']
    assert shorter['fft_length'] == small['fft_length']


def test_ancestor_cgroup_limit_overrides_host_memory(tmp_path):
    proc,groups = tmp_path/'proc',tmp_path/'groups'
    (proc/'self').mkdir(parents=True)
    (proc/'meminfo').write_text('MemAvailable: 1000000 kB\n')
    (proc/'self/cgroup').write_text('0::/jobs/example/step/task\n')
    job = groups/'jobs/example'
    job.mkdir(parents=True)
    (job/'memory.max').write_text('100000000')
    (job/'memory.current').write_text('40000000')
    result = msd_memory.available_memory(proc,groups)
    assert result['available_bytes'] == 60000000
    assert len(result['sources']) == 2


def test_v1_cgroup_limit_is_respected(tmp_path):
    proc,groups = tmp_path/'proc',tmp_path/'groups'
    (proc/'self').mkdir(parents=True)
    (proc/'self/cgroup').write_text('7:memory:/job/task\n')
    job=groups/'memory/job';job.mkdir(parents=True)
    (job/'memory.limit_in_bytes').write_text('1000000')
    (job/'memory.usage_in_bytes').write_text('900000')
    assert msd_memory.available_memory(proc,groups)['available_bytes'] == 100000


def test_unlimited_group_does_not_override_host_memory(tmp_path):
    proc,groups = tmp_path/'proc',tmp_path/'groups'
    (proc/'self').mkdir(parents=True)
    (proc/'meminfo').write_text('MemAvailable: 100 kB\n')
    (proc/'self/cgroup').write_text('0::/job\n')
    job=groups/'job';job.mkdir(parents=True)
    (job/'memory.max').write_text('max')
    (job/'memory.current').write_text('90000')
    assert msd_memory.available_memory(proc,groups)['available_bytes'] == 102400


def test_budget_reserves_memory_and_user_cap_cannot_relax_it(monkeypatch):
    monkeypatch.setattr(msd_memory,'available_memory',lambda: {'available_bytes':1000,'sources':[]})
    estimate={'estimated_peak_bytes':801}
    assert msd_memory.memory_preflight(estimate)['fits_budget'] is False
    assert msd_memory.memory_preflight(estimate,100)['budget_bytes'] == 800
    assert msd_memory.memory_preflight({'estimated_peak_bytes':800})['fits_budget'] is True
    assert msd_memory.memory_preflight({'estimated_peak_bytes':1},100/msd_memory.GIB)['budget_bytes'] == 100


def test_unknown_availability_allows_explicit_budget(monkeypatch,tmp_path):
    assert msd_memory.available_memory(tmp_path/'missing',tmp_path/'also_missing')['available_bytes'] is None
    monkeypatch.setattr(msd_memory,'available_memory',lambda: {'available_bytes':None,'sources':[]})
    no_cap=msd_memory.memory_preflight({'estimated_peak_bytes':1000})
    assert no_cap['fits_budget'] is None
    assert 'availability unknown' in msd_memory.memory_message(no_cap)
    assert msd_memory.memory_preflight({'estimated_peak_bytes':1000},100/msd_memory.GIB)['fits_budget'] is False


@pytest.mark.parametrize('limit',[0,-1,float('nan'),float('inf')])
def test_invalid_memory_cap_is_rejected(limit):
    with pytest.raises(ValueError,match='finite and positive'):
        msd_memory.memory_preflight({'estimated_peak_bytes':1},limit)






@pytest.mark.parametrize('version',[1,2])
@pytest.mark.parametrize('cache_state',['valid','invalid','negative'])
def test_cgroup_inactive_cache_is_reclaimable_with_safe_fallback(tmp_path,monkeypatch,version,cache_state):
    proc,groups=tmp_path/'proc',tmp_path/'groups'
    (proc/'self').mkdir(parents=True)
    if version==2:
        (proc/'self/cgroup').write_text('0::/job/task\n')
        job=groups/'job';limit_name,current_name,key='memory.max','memory.current','inactive_file'
    else:
        (proc/'self/cgroup').write_text('7:memory:/job/task\n')
        job=groups/'memory/job';limit_name,current_name,key='memory.limit_in_bytes','memory.usage_in_bytes','total_inactive_file'
    job.mkdir(parents=True)
    (job/limit_name).write_text('8000000')
    (job/current_name).write_text('6200000')
    content={'valid':f'{key} 5000000\n','invalid':f'{key} bad\n','negative':f'{key} -1\n'}[cache_state]
    (job/'memory.stat').write_text(content)
    detected=msd_memory.available_memory(proc,groups)
    assert detected['available_bytes']==(6800000 if cache_state=='valid' else 1800000)
    assert detected['sources'][0]['inactive_file_accounted'] is (cache_state=='valid')
    monkeypatch.setattr(msd_memory,'available_memory',lambda:detected)
    report=msd_memory.memory_preflight({'estimated_peak_bytes':1510000})
    assert report['fits_budget'] is (cache_state=='valid')


@pytest.mark.parametrize('available',[None,1000])
def test_huge_finite_cap_does_not_overflow(monkeypatch,available):
    monkeypatch.setattr(msd_memory,'available_memory',lambda:{'available_bytes':available,'sources':[]})
    report=msd_memory.memory_preflight({'estimated_peak_bytes':1},1e300)
    assert report['user_limit_bytes']>10**308
    assert report['fits_budget'] is True
    if available is not None:assert report['budget_bytes']==800
    assert 'Memory preflight' in msd_memory.memory_message(report)
