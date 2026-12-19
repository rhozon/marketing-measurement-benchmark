{{ config(enabled=var('has_journeys', false) and var('with_oracle', false)) }}
-- ORACLE: every journey row, tracked or not (journeys_full.parquet). Built only on request, for the
-- no-signal-loss arm of spec 4.1. No mart refs this model and no estimator may read it otherwise.
select person_id, uf, ts, event, channel, value, tracked
from read_parquet('{{ var("world_dir") }}/journeys_full.parquet')
