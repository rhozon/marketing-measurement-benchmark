select
    uf,
    date_trunc('week', date) as week,
    sum(orders) as orders,
    sum(sales) as sales,
    max(discount_depth) as promo_depth
from {{ ref('int_erp_daily') }}
group by 1, 2
