{{ config(tags=['careful_only']) }}
-- Reconciliation: every TV week reported belongs to a week the ERP knows.
select t.uf, t.week
from {{ ref('int_tv_weekly') }} as t
left join {{ ref('int_erp_weekly') }} as e on e.uf = t.uf and e.week = t.week
where e.uf is null
