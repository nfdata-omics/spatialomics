process READ_SAMPLE_METADATA {
    label 'process_single'
    container 'docker.io/nfdata/spatialdata:v0.7.2'
    cache 'deep'

    input:
    path sheet
    val sample_ids

    output:
    path 'annotations.json', emit: annotations
    tuple val("${task.process}"), val('container'), val('docker.io/nfdata/spatialdata:v0.7.2'),
        emit: versions_container, topic: versions

    script:
    def delimiter = sheet.name.toLowerCase(java.util.Locale.ROOT).endsWith('.tsv') ? 'tab' : 'comma'
    def samples = groovy.json.JsonOutput.toJson(sample_ids)
    def quoted_sheet = sheet.name.replace("'", "'\"'\"'")
    """
    cat << 'END_SAMPLE_IDS' > sample_ids.json
${samples}
END_SAMPLE_IDS

    read_sample_metadata.py './${quoted_sheet}' ${delimiter} sample_ids.json annotations.json
    """
}
