{{ config(tags=['careful_only']) }}
-- After dedup each channel, day, UF and campaign appears once.
select channel, date, uf, campaign_id, count(*) as n
from {{ ref('int_media_dedup') }}
group by 1, 2, 3, 4
having count(*) > 1
