-- Finance record of the billed spend by platform and month, in reais (no platform defect touches it).
select
    platform,
    cast(month as date) as month,
    cast(billed_spend as decimal(18, 2)) as billed_spend
from {{ raw_csv('invoice') }}
