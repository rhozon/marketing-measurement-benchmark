select date, uf, visits, brand_queries
from {{ ref('stg_web_analytics') }}
qualify {{ latest('date, uf') }}
