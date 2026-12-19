{{ config(tags=['careful_only']) }}
-- Reconciliation: no UF-week keeps platform conversions under half of the UF's own ratio to ERP orders
-- without the tracking flag. Rows returned are breaks the flag missed.
select uf, week, ratio, ratio_ref
from {{ ref('int_recon_platform_erp') }}
where not tracking_flag and ratio < 0.5 * ratio_ref
