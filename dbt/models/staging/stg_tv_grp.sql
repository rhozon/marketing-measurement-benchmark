{{ config(materialized='incremental', incremental_strategy='append') }}
-- TV GRP report, weekly by praca (UF) and campaign.
select
    cast(week_start as date) as week,
    state as uf,
    campaign_id,
    campaign_name as campaign_name_raw,
    cast(grp as double) as grp,
    cast(investment as decimal(18, 2)) as spend_raw,
    cast(loaded_at as timestamp) as loaded_at
from {{ raw_csv('tv_grp') }}
{{ new_batches() }}
