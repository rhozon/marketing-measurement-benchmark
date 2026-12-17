"""Draw rule of the pilot geo tests (ruling R17)."""
from mixsim.anchors import load_ufs
from scripts import pilot_world as pw
from scripts.pilot_world import EXCLUDED_UFS, N_TEST_UFS, draw_pool, draw_test_ufs


def test_draw_rule():
    ufs = load_ufs().set_index("uf")
    pool = draw_pool()
    assert "RS" not in pool and len(pool) == 15
    for seed in range(31000, 31020):
        drawn = draw_test_ufs(seed)
        assert drawn == draw_test_ufs(seed)               # one draw per seed
        assert len(set(drawn)) == N_TEST_UFS and set(drawn) <= set(pool)
        assert ufs.loc[drawn, "region"].nunique() >= 4
        assert not set(drawn) & set(EXCLUDED_UFS)
        t1, t2 = pw.tests_for(seed)
        assert t1.ufs == t2.ufs == drawn
    assert len({tuple(draw_test_ufs(s)) for s in range(31000, 31020)}) > 1
