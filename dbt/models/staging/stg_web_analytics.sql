{{ config(materialized='incremental', incremental_strategy='append') }}
-- Site analytics, daily by UF.
select
    cast(date as date) as date,
    state as uf,
    cast(sessions as bigint) as visits,
    cast(brand_queries as bigint) as brand_queries,
    cast(loaded_at as timestamp) as loaded_at
from {{ raw_csv('web_analytics') }}
{{ new_batches() }}
