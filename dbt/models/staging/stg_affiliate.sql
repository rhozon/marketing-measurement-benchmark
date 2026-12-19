{{ config(materialized='incremental', incremental_strategy='append') }}
-- Affiliate network export. The commission is in centavos (column `unit`); there are no impressions.
select
    'affiliate' as source,
    'affiliate' as channel,
    cast(date as date) as date,
    state as uf,
    campaign_id,
    campaign_name as campaign_name_raw,
    cast(commission as decimal(18, 2)) as spend_raw,
    unit,
    cast(null as bigint) as impressions,
    cast(clicks as bigint) as clicks,
    cast(sales_count as bigint) as conversions,
    cast(loaded_at as timestamp) as loaded_at
from {{ raw_csv('affiliate') }}
{{ new_batches() }}
