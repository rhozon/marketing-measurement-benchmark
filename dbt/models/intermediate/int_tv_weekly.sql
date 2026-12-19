with named as (
    select *, {{ collapse_name('campaign_name_raw') }} as name_collapsed
    from {{ ref('stg_tv_grp') }}
)
select
    week,
    uf,
    campaign_id,
    {{ finish_name('name_collapsed') }} as campaign_name_clean,
    grp,
    spend_raw as spend,
    loaded_at
from named
qualify {{ latest('week, uf, campaign_id') }}
