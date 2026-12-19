-- Platform conversions against ERP orders by UF and week. A week whose ratio falls under half of the
-- UF's own median ratio over the 25 weeks around it is a tracking break: the platform lost the
-- conversions, the ERP did not.
with plat as (
    select uf, week, sum(conversions) as platform_conv
    from {{ ref('int_media_weekly') }}
    group by 1, 2
),
joined as (
    select
        e.uf,
        e.week,
        coalesce(p.platform_conv, 0) as platform_conv,
        e.orders,
        coalesce(p.platform_conv, 0) * 1.0 / nullif(e.orders, 0) as ratio
    from {{ ref('int_erp_weekly') }} as e
    left join plat as p on p.uf = e.uf and p.week = e.week
),
indexed as (
    select *, row_number() over (partition by uf order by week) as k
    from joined
),
paired as (
    select a.uf, a.week, a.platform_conv, a.orders, a.ratio, b.ratio as ratio_b
    from indexed as a
    inner join indexed as b on b.uf = a.uf and b.k between a.k - 12 and a.k + 12
),
rolled as (
    select distinct
        uf,
        week,
        platform_conv,
        orders,
        ratio,
        quantile_cont(ratio_b, 0.5) over (partition by uf, week) as ratio_ref
    from paired
)
select
    uf,
    week,
    platform_conv,
    orders,
    ratio,
    ratio_ref,
    coalesce(ratio < 0.5 * ratio_ref, false) as tracking_flag
from rolled
