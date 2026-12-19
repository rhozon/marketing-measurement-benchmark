{{ config(tags=['careful_only']) }}
-- One row per UF and week.
select uf, week, count(*) as n
from {{ ref('mmm_geo_week') }}
group by 1, 2
having count(*) > 1
