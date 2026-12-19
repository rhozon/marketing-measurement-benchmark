{{ config(materialized='incremental', incremental_strategy='append') }}
-- Display network export, daily by UF and campaign; online video and remarketing.
select
    'display' as source,
    case ad_format when 'video' then 'video' else 'retarget' end as channel,
    cast(date as date) as date,
    state as uf,
    campaign_id,
    campaign_name as campaign_name_raw,
    cast(spend as decimal(18, 2)) as spend_raw,
    'BRL' as unit,
    cast(impressions as bigint) as impressions,
    cast(clicks as bigint) as clicks,
    cast(post_click_conversions as bigint) as conversions,
    cast(loaded_at as timestamp) as loaded_at
from {{ raw_csv('display') }}
{{ new_batches() }}
