{{ config(tags=['careful_only']) }}
-- Reconciliation: the ERP weeks and the site analytics weeks are the same set of UF-weeks.
select coalesce(e.uf, w.uf) as uf, coalesce(e.week, w.week) as week
from {{ ref('int_erp_weekly') }} as e
full outer join {{ ref('int_web_weekly') }} as w on w.uf = e.uf and w.week = e.week
where e.uf is null or w.uf is null
