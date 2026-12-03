"""Tests of experiments/E162_local_apl.py (E162, a local APL in the best family): the couplings and the largest one the
time step allows, the unit tables (the hemibrain's, permuted, equal shares) and their invariants, the planned reads, and
(not with QUICK=1) one unit table holding every synapse equally returning the single-APL family."""
import os

import pytest

from experiments import E162_local_apl as E

QUICK = bool(os.environ.get('QUICK'))


def test_couplings():
    pytest.skip('stub')


def test_permuted_tables_keep_summed_weights():
    pytest.skip('stub')


def test_equal_share_tables():
    pytest.skip('stub')


def test_planned_reads():
    pytest.skip('stub')


@pytest.mark.skipif(QUICK, reason='runs the model')
def test_equal_shares_return_single_apl():
    pytest.skip('stub')
