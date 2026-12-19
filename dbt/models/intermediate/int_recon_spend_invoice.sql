-- Platform spend after staging (dedup and unit fix in the careful arm) against the invoice, by
-- platform and month. Tolerance 0.5% of the invoice: a platform that reports in UTC moves at most
-- the last 3 hours of a month to the next one, 3/24 of one day of about 30, that is 0.4% of the
-- month at the worst; a duplicated row or a centavos amount is far beyond it.
with platform as (
    select
        case channel
            when 'video' then 'display'
            when 'retarget' then 'display'
            when 'search_generic' then 'search'
            when 'search_brand' then 'search'
            else channel
        end as platform,
        date_trunc('month', date) as month,
        spend
    from {{ ref('int_media_dedup') }}
    union all
    select 'tv' as platform, date_trunc('month', week) as month, spend
    from {{ ref('int_tv_weekly') }}
),
summed as (
    select platform, month, sum(spend) as platform_spend
    from platform
    group by 1, 2
)
select
    i.platform,
    i.month,
    i.billed_spend,
    coalesce(s.platform_spend, 0) as platform_spend,
    abs(coalesce(s.platform_spend, 0) - i.billed_spend) > 0.005 * i.billed_spend + 0.005 as flag
from {{ ref('stg_invoice') }} as i
left join summed as s on s.platform = i.platform and s.month = i.month
