-- Bot clicks: a row whose clicks pass 4 times what its impressions give at the median click rate of
-- the same channel, UF and week, plus 20, is flagged and its clicks are re-estimated from that rate.
with base as (
    select
        *,
        clicks_raw * 1.0 / nullif(impressions, 0) as ctr
    from {{ ref('int_media_dedup') }}
),
rated as (
    select
        *,
        quantile_cont(ctr, 0.5) over (partition by channel, uf, date_trunc('week', date)) as ctr_ref
    from base
),
flagged as (
    select
        *,
        coalesce(impressions > 0 and clicks_raw > 4 * impressions * coalesce(ctr_ref, 0) + 20, false) as bot_flag
    from rated
)
select
    source,
    channel,
    date,
    uf,
    campaign_id,
    campaign_name_clean,
    spend,
    impressions,
    clicks_raw,
    case when bot_flag then cast(round(impressions * ctr_ref) as bigint) else clicks_raw end as clicks,
    bot_flag,
    conversions,
    loaded_at
from flagged
