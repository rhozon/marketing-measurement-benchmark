{{ config(materialized='incremental', incremental_strategy='append') }}
-- Social network export, daily by UF and campaign.
select
    'social' as source,
    'social' as channel,
    cast(date as date) as date,
    state as uf,
    campaign_id,
    campaign_name as campaign_name_raw,
    cast(amount_spent as decimal(18, 2)) as spend_raw,
    'BRL' as unit,
    cast(impressions as bigint) as impressions,
    cast(link_clicks as bigint) as clicks,
    cast(results as bigint) as conversions,
    cast(loaded_at as timestamp) as loaded_at
from {{ raw_csv('social') }}
{{ new_batches() }}
