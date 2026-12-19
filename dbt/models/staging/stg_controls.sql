{{ config(enabled=var('has_controls', false)) }}
-- Public controls of the world: PMC demand and calendar events by UF and week (real anchors).
select * from read_parquet('{{ var("world_dir") }}/controls.parquet')
