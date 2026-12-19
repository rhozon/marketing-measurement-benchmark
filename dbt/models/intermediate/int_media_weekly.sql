select
    uf,
    date_trunc('week', date) as week,
    channel,
    sum(spend) as spend,
    sum(impressions) as impressions,
    sum(clicks) as clicks,
    sum(conversions) as conversions,
    sum(case when bot_flag then 1 else 0 end) as n_bot_rows
from {{ ref('int_media_daily') }}
group by 1, 2, 3
