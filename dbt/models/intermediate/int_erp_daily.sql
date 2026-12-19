-- ERP hours to Brasilia days. Hours exported in UTC (suffix Z) are read with their offset, which puts
-- them on the right day and week; the careless arm reads the date as written.
with hours as (
    select *
    from {{ ref('stg_erp_sales') }}
    qualify {{ latest('uf, ts_raw') }}
)
select
    uf,
    {{ erp_date() }} as date,
    sum(orders) as orders,
    sum(sales) as sales,
    max(discount_depth) as discount_depth
from hours
group by 1, 2
