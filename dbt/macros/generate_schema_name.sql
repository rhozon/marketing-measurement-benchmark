{# The careless arm lives in the same file under careless_<schema>, same table names. #}
{% macro generate_schema_name(custom_schema_name, node) -%}
    {%- set prefix = 'careless_' if var('careless', false) else '' -%}
    {{ prefix ~ ((target.schema if custom_schema_name is none else custom_schema_name) | trim) }}
{%- endmacro %}
