-- The media team's plan for the next year (budget of 2024 times the growth of 2025, from configs/world.yaml).
select channel, cast(plan_year as integer) as year, cast(team_plan as double) as team_plan
from read_csv('{{ var("design_dir") }}/team_plan.csv', header = true, all_varchar = true)
