{{ config(enabled=var('has_journeys', false) and not var('careless', false)) }}
{# Journeys for attribution (Task 9): the tracked rows of the observed view. The oracle model
   stg_journeys_oracle is never upstream of this one. #}
select person_id, uf, ts, event, channel, value, tracked
from {{ ref('stg_journeys') }}
where tracked
