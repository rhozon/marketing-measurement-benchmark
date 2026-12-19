{{ config(materialized='incremental', incremental_strategy='append') }}
-- ERP sales, hourly by UF. `ts` carries its offset: -03:00 (Brasilia) or Z (UTC).
select
    ts as ts_raw,
    cast(ts as timestamptz) as ts_utc,
    state as uf,
    cast(orders as bigint) as orders,
    cast(net_sales as decimal(18, 2)) as sales,
    cast(discount_depth as double) as discount_depth,
    cast(loaded_at as timestamp) as loaded_at
from {{ raw_csv('erp_sales') }}
{{ new_batches() }}
