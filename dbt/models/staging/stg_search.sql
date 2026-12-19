{{ config(materialized='incremental', incremental_strategy='append') }}
-- Search platform export, daily by UF and campaign; generic and brand campaigns.
select
    'search' as source,
    case campaign_type when 'brand' then 'search_brand' else 'search_generic' end as channel,
    cast(date as date) as date,
    state as uf,
    campaign_id,
    campaign_name as campaign_name_raw,
    cast(cost as decimal(18, 2)) as spend_raw,
    'BRL' as unit,
    cast(impressions as bigint) as impressions,
    cast(clicks as bigint) as clicks,
    cast(conversions as bigint) as conversions,
    cast(loaded_at as timestamp) as loaded_at
from {{ raw_csv('search') }}
{{ new_batches() }}
