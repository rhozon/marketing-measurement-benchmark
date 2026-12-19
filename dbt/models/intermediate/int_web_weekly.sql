select uf, date_trunc('week', date) as week, sum(visits) as visits, sum(brand_queries) as brand_queries
from {{ ref('int_web_daily') }}
group by 1, 2
