"""Monte Carlo worlds (Task 12): the per-rep re-draw of the geo tests under the
Task 5 rule (ruling R18), its cross-language contract with R's allocate_strata,
the truth_e4 duplicate guard (carries 4) and --resume."""
import copy
import json

import pytest

from mixsim.anchors import ROOT
from mixsim.interventions import GeoTest, Interventions
from mixsim.world import load_config
from scripts import mc_worlds as mc

CFG_A = load_config(ROOT / "configs" / "world.yaml", "a")
DESIGN = mc.load_design()
ADJ = mc.load_adjacency()


def test_allocate_strata_pins_the_cross_language_cases():
    # the same two cases test-perf.R pins for R's allocate_strata (carries 5)
    assert mc.allocate_strata({1: 9, 2: 9, 3: 8}, 6) == {1: 2, 2: 2, 3: 2}
    assert mc.allocate_strata({1: 9, 2: 9, 3: 7}, 10) == {1: 4, 2: 3, 3: 3}
    assert mc.allocate_strata({1: 9, 2: 9, 3: 7}, 2) == {1: 1, 2: 1, 3: 0}
    with pytest.raises(ValueError, match="more than"):
        mc.allocate_strata({1: 2, 2: 2}, 5)


def test_draws_follow_the_task5_rule():
    rule = DESIGN["rule"]
    for r in range(20):
        tests = mc.draw_design(DESIGN, CFG_A, mc.rep_seed(r), ADJ)
        assert [t["test_id"] for t in tests] == ["T1", "T2", "T3"]
        for t, spec in zip(tests, DESIGN["tests"]):
            treat, control, buffer, exclude = (set(t[k]) for k in ("ufs", "controls", "buffer", "exclude"))
            assert (t["start"], t["end"], t["scale"], t["channel"]) == (spec["start"], spec["end"], spec["scale"],
                                                                      spec["channel"])
            assert len(treat) == spec["n_treat"]
            assert treat <= set(rule["pool"]) and "SP" not in treat          # SP is capped, never treated
            assert len(control) >= rule["min_donors"]
            assert not (treat & control or treat & buffer or control & buffer or exclude & (treat | control))
            assert treat | control | buffer | exclude == set(CFG_A["ufs"])
            assert set(t["exclude_donors"]) == buffer | exclude
            by_stratum = {}
            for u in treat:
                by_stratum[rule["strata"][u]] = by_stratum.get(rule["strata"][u], 0) + 1
            sizes = {}
            for u in set(rule["pool"]) - exclude:
                sizes[rule["strata"][u]] = sizes.get(rule["strata"][u], 0) + 1
            want = {g: n for g, n in mc.allocate_strata(sizes, spec["n_treat"]).items() if n}
            assert by_stratum == want
        t1, t2, t3 = tests
        assert "RS" not in set(t2["ufs"]) | set(t2["controls"]) | set(t3["ufs"]) | set(t3["controls"])
        assert set(t2["exclude"]) == set(t3["exclude"]) == {"RS"} and t1["exclude"] == []
        assert t1["buffer"] == [] and t2["buffer"] == []
        spill = {n for u in t3["ufs"] for n in ADJ[u]} - set(t3["ufs"]) - set(t3["exclude"])
        assert set(t3["buffer"]) == spill                                    # neighbours of the drawn tv UFs


def test_draws_are_seeded_and_differ_across_reps():
    a = mc.draw_design(DESIGN, CFG_A, mc.rep_seed(0), ADJ)
    assert a == mc.draw_design(DESIGN, CFG_A, mc.rep_seed(0), ADJ)
    draws = {tuple(t["ufs"]) for r in range(10) for t in mc.draw_design(DESIGN, CFG_A, mc.rep_seed(r), ADJ)
             if t["test_id"] == "T2"}
    assert len(draws) > 5
    assert mc.rep_seed(3) == mc.MC_SEED + 3                                  # one seed per rep in every scenario


def test_shocks_come_from_the_yaml_rule():
    # carries 6: the shock table is read from the design passed in, never a hard-coded copy
    design = copy.deepcopy(DESIGN)
    design["rule"]["shock_exclusions"]["shocks"].append({"uf": "MG", "from": "2024-01-01", "to": "2024-02-01"})
    for r in range(5):
        t1 = mc.draw_design(design, CFG_A, mc.rep_seed(r), ADJ)[0]
        assert t1["exclude"] == ["MG"] and "MG" not in t1["ufs"] + t1["controls"]
    design["rule"]["shock_exclusions"]["shocks"] = []
    t2 = mc.draw_design(design, CFG_A, mc.rep_seed(0), ADJ)[1]
    assert t2["exclude"] == []


def test_yaml_buffer_of_t3_is_not_the_rule():
    # carries 7: experiments.yaml lists world-v1's drawn buffer for T3; the rule's fixed buffer is
    # empty, so a rep's buffer is only the neighbours of its own treated UFs
    yaml_buffer = set(DESIGN["tests"][2]["buffer"])
    assert yaml_buffer
    assert mc.fixed_buffer(DESIGN["rule"]) == []
    assert DESIGN["tests"][2]["buffer_rule"] == "neighbors_of_treated"


def test_small_scenario_has_no_geo_tests():
    # ruling R86: a 5-UF advertiser cannot meet the Task 5 rule, so scenario f runs no geo tests
    cfg_f = load_config(ROOT / "configs" / "world.yaml", "f")
    assert mc.rep_tests("f", DESIGN, cfg_f, mc.rep_seed(0), ADJ) == []
    assert "Task 5 rule" in mc.NO_GEO_TESTS["f"]
    # the rule itself still refuses 5 UFs: no scenario loses its tests without a ruling
    with pytest.raises(ValueError, match="cannot run here"):
        mc.draw_design(DESIGN, cfg_f, mc.rep_seed(0), ADJ)
    assert [t["test_id"] for t in mc.rep_tests("a", DESIGN, CFG_A, mc.rep_seed(0), ADJ)] == ["T1", "T2", "T3"]


def test_e4_guard_rejects_duplicate_test_ids():
    # carries 4: mixsim's truth_e4 applies a test twice when base already holds it (frozen, R44)
    t = GeoTest("T2", "social", ["AC"], "2024-08-05", "2024-09-23", 1.5)
    u = GeoTest("T3", "tv", ["AL"], "2024-10-07", "2024-11-11", 0.0)
    mc.check_e4_tests(Interventions(), [t, u])
    mc.check_e4_tests(Interventions(geo_tests=[u]), [t])
    with pytest.raises(ValueError, match="T2"):
        mc.check_e4_tests(Interventions(geo_tests=[t]), [t, u])
    with pytest.raises(ValueError, match="T3"):
        mc.check_e4_tests(Interventions(), [t, u, u])


def test_resume_skips_done_reps(tmp_path):
    calls = []

    def writer(scenario, rep, out, people):
        calls.append(rep)
        d = mc.rep_dir(out, scenario, rep)
        d.mkdir(parents=True, exist_ok=True)
        (d / mc.DONE).write_text(json.dumps({"rep": rep}), encoding="utf-8")

    mc.run("a", 3, tmp_path, 1000, resume=False, writer=writer)
    assert sorted(calls) == [0, 1, 2]
    calls.clear()
    (mc.rep_dir(tmp_path, "a", 1) / mc.DONE).unlink()                       # rep 1 interrupted
    done = mc.run("a", 4, tmp_path, 1000, resume=True, writer=writer)
    assert sorted(calls) == [1, 3] and sorted(done) == [1, 3]
    with pytest.raises(FileExistsError, match="--resume"):
        mc.run("a", 2, tmp_path, 1000, resume=False, writer=writer)
    calls.clear()
    mc.run("a", 2, tmp_path, 1000, resume=True, writer=writer, start=5)
    assert sorted(calls) == [5, 6]
