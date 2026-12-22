{# UF-week panel for the MMM (and the classification check): the observed panel's columns, the public controls, the
   tracking flag and the bot rows re-estimated. Platform conversions are NULL in a flagged week;
   platform_conv_total keeps the total as exported, for the reconciliation. #}
{% set priced = ['video', 'social', 'retarget', 'search_generic', 'search_brand'] %}
{% set online = ['video', 'social', 'retarget', 'search_generic', 'search_brand', 'affiliate'] %}
with media as (
    select
        uf,
        week,
        {% for c in online %}
        sum(case when channel = '{{ c }}' then spend end) as spend_{{ c }},
        {% endfor %}
        {% for c in priced %}
        sum(case when channel = '{{ c }}' then impressions end) as impr_{{ c }},
        {% endfor %}
        {% for c in online %}
        sum(case when channel = '{{ c }}' then clicks end) as clicks_{{ c }},
        {% endfor %}
        {% for c in online %}
        sum(case when channel = '{{ c }}' then conversions end) as conv_{{ c }},
        {% endfor %}
        sum(n_bot_rows) as n_bot_rows
    from {{ ref('int_media_weekly') }}
    group by 1, 2
),
tv as (
    select uf, week, sum(spend) as spend_tv, sum(grp) as grp_tv
    from {{ ref('int_tv_weekly') }}
    group by 1, 2
)
select
    e.uf,
    e.week,
    cast(coalesce(tv.spend_tv, 0) as double) as spend_tv,
    {% for c in online %}
    cast(coalesce(m.spend_{{ c }}, 0) as double) as spend_{{ c }},
    {% endfor %}
    coalesce(tv.grp_tv, 0.0) as grp_tv,
    {% for c in priced %}
    cast(coalesce(m.impr_{{ c }}, 0) as bigint) as impr_{{ c }},
    {% endfor %}
    {% for c in online %}
    cast(coalesce(m.clicks_{{ c }}, 0) as bigint) as clicks_{{ c }},
    {% endfor %}
    cast(coalesce(w.brand_queries, 0) as bigint) as brand_queries,
    cast(coalesce(w.visits, 0) as bigint) as visits,
    cast(e.orders as bigint) as orders,
    cast(e.sales as double) as sales,
    e.promo_depth,
    {% for c in online %}
    case when r.tracking_flag then null else cast(coalesce(m.conv_{{ c }}, 0) as bigint) end as platform_conv_{{ c }},
    {% endfor %}
    {% if var('has_controls', false) %}
    c.pmc_demand,
    c.ev_black_friday,
    c.ev_black_friday_pre,
    c.ev_carnival,
    c.ev_christmas,
    c.ev_christmas_pre,
    c.ev_holiday,
    c.ev_mothers_day,
    {% endif %}
    cast(r.platform_conv as bigint) as platform_conv_total,
    r.tracking_flag,
    cast(coalesce(m.n_bot_rows, 0) as bigint) as n_bot_rows
from {{ ref('int_erp_weekly') }} as e
left join media as m on m.uf = e.uf and m.week = e.week
left join tv on tv.uf = e.uf and tv.week = e.week
left join {{ ref('int_web_weekly') }} as w on w.uf = e.uf and w.week = e.week
left join {{ ref('int_recon_platform_erp') }} as r on r.uf = e.uf and r.week = e.week
{% if var('has_controls', false) %}
left join {{ ref('stg_controls') }} as c on c.uf = e.uf and c.week = e.week
{% endif %}
order by e.uf, e.week
