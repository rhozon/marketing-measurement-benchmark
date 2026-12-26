"""The weekly Airflow DAG (dags/weekly_mix.py).

With airflow importable (the CI job that installs it), the DAG folder is loaded by a DagBag,
which must report no import error, and the task order is read from the parsed DAG. Without
airflow (this laptop: Airflow does not run natively on Windows), the same interface
is checked on the file's syntax tree: the dag_id, the five task ids, the chain
ingest >> dbt_build >> anomalies >> tar_make >> report, and tar_make as a BashOperator running
Rscript -e "targets::tar_make()".
"""
from __future__ import annotations

import ast
import importlib.util
import inspect
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DAG_FILE = ROOT / "dags" / "weekly_mix.py"
DAG_ID = "weekly_mix"
ORDER = ["ingest", "dbt_build", "anomalies", "tar_make", "report"]
TAR_MAKE = 'Rscript -e "targets::tar_make()"'


def _call_name(node: ast.AST) -> str | None:
    f = node.func if isinstance(node, ast.Call) else None
    if isinstance(f, ast.Name):
        return f.id
    if isinstance(f, ast.Attribute):
        return f.attr
    return None


def _keyword(call: ast.Call, name: str):
    for k in call.keywords:
        if k.arg == name:
            return k.value
    return None


def _rshift_chain(node: ast.AST) -> list[str]:
    """Variable names of a chain a >> b >> c, left to right ([] if it is not one)."""
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.RShift):
        left, right = _rshift_chain(node.left), _rshift_chain(node.right)
        return left + right if left and right else []
    return [node.id] if isinstance(node, ast.Name) else []


def _check_structure(path: Path) -> None:
    tree = ast.parse(path.read_text(encoding="utf-8"))
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)]
    dags = [c for c in calls if _call_name(c) == "DAG"]
    ids = [_keyword(c, "dag_id") or (c.args[0] if c.args else None) for c in dags]
    assert [i.value for i in ids if isinstance(i, ast.Constant)] == [DAG_ID]

    tasks = {}                                   # variable name -> (task_id, operator call)
    for n in ast.walk(tree):
        if isinstance(n, ast.Assign) and isinstance(n.value, ast.Call) and len(n.targets) == 1 \
                and isinstance(n.targets[0], ast.Name):
            tid = _keyword(n.value, "task_id")
            if isinstance(tid, ast.Constant):
                tasks[n.targets[0].id] = (tid.value, n.value)
    assert sorted(t for t, _ in tasks.values()) == sorted(ORDER)

    chains = [_rshift_chain(n.value) for n in ast.walk(tree) if isinstance(n, ast.Expr)]
    chains = [c for c in chains if c]
    assert len(chains) == 1, chains
    assert [tasks[v][0] for v in chains[0]] == ORDER

    by_id = {t: call for t, call in tasks.values()}
    assert _call_name(by_id["tar_make"]) == "BashOperator"
    cmd = _keyword(by_id["tar_make"], "bash_command")
    assert isinstance(cmd, ast.Constant) and cmd.value == TAR_MAKE


def _dagbag():
    try:
        from airflow.dag_processing.dagbag import DagBag
    except ImportError:
        from airflow.models.dagbag import DagBag
    # Airflow 3.4 dropped include_examples; there the setting core.load_examples decides (off in CI).
    known = inspect.signature(DagBag.__init__).parameters
    extra = {"include_examples": False} if "include_examples" in known else {}
    return DagBag(dag_folder=str(DAG_FILE.parent), **extra)


def _check_dagbag() -> None:
    bag = _dagbag()
    assert bag.import_errors == {}
    dag = bag.dags[DAG_ID]
    assert sorted(dag.task_ids) == sorted(ORDER)
    for a, b in zip(ORDER, ORDER[1:]):
        assert dag.get_task(a).downstream_task_ids == {b}, (a, b)
    assert dag.get_task(ORDER[0]).upstream_task_ids == set()
    assert dag.get_task(ORDER[-1]).downstream_task_ids == set()
    t = dag.get_task("tar_make")
    assert type(t).__name__ == "BashOperator"
    assert t.bash_command == TAR_MAKE


def test_dag_imports_and_order():
    assert DAG_FILE.exists(), DAG_FILE
    if importlib.util.find_spec("airflow") is None:
        _check_structure(DAG_FILE)       # this laptop
    else:
        _check_dagbag()                  # the CI job with airflow installed
