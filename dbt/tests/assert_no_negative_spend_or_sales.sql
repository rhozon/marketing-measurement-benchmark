select uf, week
from {{ ref('mmm_geo_week') }}
where sales < 0 or orders < 0
   or spend_tv < 0 or spend_video < 0 or spend_social < 0 or spend_retarget < 0
   or spend_search_generic < 0 or spend_search_brand < 0 or spend_affiliate < 0
