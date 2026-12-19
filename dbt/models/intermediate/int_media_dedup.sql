-- The four daily platform exports on one grain: the latest export of each (channel, day, UF, campaign)
-- wins, so duplicated rows and restated conversions resolve; the affiliate commission goes from
-- centavos to reais. The careless arm keeps every row and the raw amounts.
with u as (
    select * from {{ ref('stg_search') }}
    union all select * from {{ ref('stg_social') }}
    union all select * from {{ ref('stg_display') }}
    union all select * from {{ ref('stg_affiliate') }}
),
named as (
    select *, {{ collapse_name('campaign_name_raw') }} as name_collapsed
    from u
)
select
    source,
    channel,
    date,
    uf,
    campaign_id,
    {{ finish_name('name_collapsed') }} as campaign_name_clean,
    {{ to_reais('spend_raw', 'unit') }} as spend,
    impressions,
    clicks as clicks_raw,
    conversions,
    loaded_at
from named
qualify {{ latest('channel, date, uf, campaign_id') }}
