{# Realised spend by year and channel, its share of the year, and the team's plan for its plan year (Task 11). #}
{% set all_channels = ['tv', 'video', 'social', 'retarget', 'search_generic', 'search_brand', 'affiliate'] %}
with long as (
    {% for c in all_channels %}
    select extract(year from week) as year, '{{ c }}' as channel, spend_{{ c }} as spend
    from {{ ref('mmm_geo_week') }}
    {% if not loop.last %}union all{% endif %}
    {% endfor %}
),
by_year as (
    select cast(year as integer) as year, channel, sum(spend) as realised_spend
    from long
    group by 1, 2
)
select
    b.year,
    b.channel,
    b.realised_spend,
    b.realised_spend / nullif(sum(b.realised_spend) over (partition by b.year), 0) as share_of_year,
    p.team_plan
from by_year as b
left join {{ ref('stg_team_plan') }} as p on p.year = b.year and p.channel = b.channel
order by b.year, b.channel
