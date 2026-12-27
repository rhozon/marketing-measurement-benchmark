-- Platform spend after staging (dedup and unit fix in the careful arm) against the invoice, by
-- platform and month. Tolerance 0.5% of the invoice: a platform that reports in UTC moves at most
-- the last 3 hours of a month to the next one, 3/24 of one day of about 30, that is 0.4% of the
-- month at the worst. A centavos amount is far beyond it. One duplicated row is not (about 0.05% of
-- a platform's month): duplicates are caught because about 5% of the rows are repeated. The careful
-- arm matches the invoice to the cent. A month only one side has counts as zero on the other.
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
    coalesce(i.platform, s.platform) as platform,
    coalesce(i.month, s.month) as month,
    cast(coalesce(i.billed_spend, 0) as decimal(18, 2)) as billed_spend,
    coalesce(s.platform_spend, 0) as platform_spend,
    abs(coalesce(s.platform_spend, 0) - coalesce(i.billed_spend, 0))
        > 0.005 * coalesce(i.billed_spend, 0) + 0.005 as flag
from {{ ref('stg_invoice') }} as i
full outer join summed as s on s.platform = i.platform and s.month = i.month
