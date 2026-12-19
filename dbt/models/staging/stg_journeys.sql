{{ config(enabled=var('has_journeys', false)) }}
-- Tracked journey rows only (journeys.parquet, the observed view). Never reads journeys_full.parquet.
select person_id, uf, ts, event, channel, value, tracked
from read_parquet('{{ var("world_dir") }}/journeys.parquet')
where tracked
