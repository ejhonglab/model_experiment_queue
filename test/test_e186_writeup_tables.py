"""analyses/E186_writeup_tables.py's pure pieces on planted values (no shared data, no model run)."""
import numpy as np
import pytest

from analyses import E186_writeup_tables as T


def test_views_rms_is_the_root_mean_square():
    assert T.views_rms(dict(strength=3.0, sharing=4.0, breadth=0.0)) == pytest.approx(np.sqrt(25 / 3))
    assert T.views_rms(dict(strength=1.0, sharing=1.0, breadth=1.0, all=7.0)) == pytest.approx(1.0)


def test_view_rows_check_the_error_over_every_view():
    vals = dict(strength=dict(P3=0.85), sharing=dict(P3=1.41), breadth=dict(P3=0.68))
    vals['all'] = dict(P3=T.views_rms(dict(strength=0.85, sharing=1.41, breadth=0.68)))
    (row,) = T.view_rows('family', vals)
    assert row['name'] == 'family' and row['wiring'] == 'P3'
    assert abs(row['all_minus_rms']) < 1e-12
    vals['all']['P3'] += 0.01
    assert T.view_rows('family', vals)[0]['all_minus_rms'] == pytest.approx(0.01)


def _rec(change, improves, stage_worse=(), cls='does not improve'):
    return dict(megamat=dict(ref=1.05, arm=1.05 + change, change=change, se=0.01, improves=improves),
                stages=dict(pn_bouton=dict(change=0.02), kc_soma=dict(change=-0.03)),
                stage_worse=list(stage_worse), guard_worse=[], panel_worse=[], cls=cls)


def test_class_row_marks_a_near_tie_where_the_classes_differ():
    held = _rec(-0.021, True, ('pn_bouton',), "one stage at another's cost")
    row = T.class_row('N2-A', held, _rec(0.003, False))
    assert row['near_tie'] and row['cls_held'] == "one stage at another's cost"
    assert row['cls_all'] == 'does not improve' and row['stage_worse'] == 'pn_bouton'
    assert row['pn_bouton_change'] == pytest.approx(0.02) and row['kc_soma_change'] == pytest.approx(-0.03)
    same = T.class_row('V-B', _rec(0.019, False), _rec(0.016, False))
    assert not same['near_tie']
    assert not T.class_row('G-A', _rec(0.01, False), None)['near_tie']
