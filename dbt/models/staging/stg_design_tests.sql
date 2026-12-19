-- Arms of the geo tests (configs/experiments.yaml flattened by scripts/build_marts.py).
select
    test_id,
    channel,
    cast(scale as double) as scale,
    cast(start as date) as start_week,
    cast("end" as date) as end_week,
    uf,
    arm
from read_csv('{{ var("design_dir") }}/design_tests.csv', header = true, all_varchar = true)
