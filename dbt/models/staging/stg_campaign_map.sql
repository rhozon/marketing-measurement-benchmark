-- Campaign to channel, from a mapping file: classification rules or embeddings (Task 8), or the oracle
-- labels. Only the search and display campaigns need it; the rest are ignored. The arm names the source.
select
    campaign_id,
    channel,
    '{{ var("mapping_arm", "unspecified") }}' as mapping_arm
from read_csv('{{ var("mapping_path") }}', header = true, all_varchar = true)
