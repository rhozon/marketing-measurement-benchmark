{# Geo test panel (Task 10): one row per test, UF in an arm and week, with the period of the test. #}
{% set all_channels = ['tv', 'video', 'social', 'retarget', 'search_generic', 'search_brand', 'affiliate'] %}
select
    t.test_id,
    t.channel,
    t.scale,
    t.uf,
    t.arm,
    w.week,
    case
        when w.week < t.start_week then 'pre'
        when w.week <= t.end_week then 'test'
        else 'post'
    end as period,
    w.orders,
    w.sales,
    w.visits,
    case t.channel
        {% for c in all_channels %}
        when '{{ c }}' then w.spend_{{ c }}
        {% endfor %}
    end as spend_channel,
    w.tracking_flag
from {{ ref('stg_design_tests') }} as t
inner join {{ ref('mmm_geo_week') }} as w on w.uf = t.uf
order by t.test_id, t.uf, w.week
