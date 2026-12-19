-- The four daily platform exports on one grain (search and display campaigns get their channel from
-- the campaign mapping, the exports do not say): the latest export of each (channel, day, UF, campaign)
-- wins, so duplicated rows and restated conversions resolve; the affiliate commission goes from
-- centavos to reais. The careless arm keeps every row and the raw amounts.
with u as (
    select * from {{ ref('stg_search') }}
    union all select * from {{ ref('stg_social') }}
    union all select * from {{ ref('stg_display') }}
    union all select * from {{ ref('stg_affiliate') }}
),
mapped as (
    select
        u.source,
        coalesce(u.channel, m.channel) as channel,
        u.date,
        u.uf,
        u.campaign_id,
        u.campaign_name_raw,
        u.spend_raw,
        u.unit,
        u.impressions,
        u.clicks,
        u.conversions,
        u.loaded_at
    from u
    left join {{ ref('stg_campaign_map') }} as m on m.campaign_id = u.campaign_id
),
named as (
    select *, {{ collapse_name('campaign_name_raw') }} as name_collapsed
    from mapped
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
