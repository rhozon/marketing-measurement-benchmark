{# Campaign name in its clean form, in two steps so that the SQL stays portable (no regex flags):
   collapse_name lower-cases, trims, turns the separators of the exports (| - . space) into
   underscores and collapses runs of them (up to 32); finish_name drops a leading utm_campaign=,
   turns a stray = into an underscore and trims underscores. mixraw.normalize_name is the same
   rule for any non-alphanumeric character. #}
{% macro collapse_name(col) -%}
    {%- set ns = namespace(x="translate(lower(trim(" ~ col ~ ")), '|-. ', '____')") -%}
    {%- for _ in range(5) -%}
        {%- set ns.x = "replace(" ~ ns.x ~ ", '__', '_')" -%}
    {%- endfor -%}
    {{ ns.x }}
{%- endmacro %}

{% macro finish_name(col) -%}
    trim(translate(case when starts_with({{ col }}, 'utm_campaign=') then substr({{ col }}, 14) else {{ col }} end, '=', '_'), '_')
{%- endmacro %}

{# All batches of one export. Every column is read as text and cast in staging. #}
{% macro raw_csv(source) -%}
    read_csv('{{ var("raw_dir") }}/{{ source }}/batch_*.csv', header = true, all_varchar = true)
{%- endmacro %}

{# Amount in reais. The affiliate export reports centavos; the careless arm skips this fix. #}
{% macro to_reais(amount, unit) -%}
    {%- if var('careless', false) -%}
    {{ amount }}
    {%- else -%}
    cast(case when {{ unit }} = 'centavos' then {{ amount }} / 100 else {{ amount }} end as decimal(18, 2))
    {%- endif -%}
{%- endmacro %}

{# Latest export of each business key wins (late restatements); the careless arm keeps every row. #}
{% macro latest(partition_by) -%}
    row_number() over (partition by {{ partition_by }} order by loaded_at desc) {{ '>= 1' if var('careless', false) else '= 1' }}
{%- endmacro %}

{# Only the batches loaded after what the staging table holds. #}
{% macro new_batches() -%}
    {%- if is_incremental() -%}
    where cast(loaded_at as timestamp) > (select coalesce(max(loaded_at), timestamp '1970-01-01') from {{ this }})
    {%- endif -%}
{%- endmacro %}

{# Day of an ERP hour in Brasilia time; the careless arm takes the date written on the timestamp (UTC for some UFs). #}
{% macro erp_date() -%}
    {%- if var('careless', false) -%}
    cast(substr(ts_raw, 1, 10) as date)
    {%- else -%}
    cast(ts_utc at time zone 'America/Sao_Paulo' as date)
    {%- endif -%}
{%- endmacro %}
