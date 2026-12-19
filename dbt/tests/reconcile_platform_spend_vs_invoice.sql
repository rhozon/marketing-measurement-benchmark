{{ config(tags=['careful_only']) }}
-- Reconciliation (spec 6.2): platform spend by platform and month within 0.5% of the invoice.
-- Rows returned are months that do not reconcile. The careless arm skips this test and shows
-- the same rows in int_recon_spend_invoice.flag.
select platform, month, billed_spend, platform_spend
from {{ ref('int_recon_spend_invoice') }}
where flag
