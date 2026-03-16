process DOWNLOAD_GUNC_DB {
    container "metashot/gunc:1.0.5-1"

    publishDir "${gunc_db_dir}", method: 'move'

    input:
    path(gunc_db_dir)

    output:
    path("*.dmnd")
    
    script:
    """
    gunc download_db ${gunc_db_dir}
    """
}

process DOWNLOAD_GTDB_TK_DB {
    container "metashot/gunc:1.0.5-1"

    publishDir "${gtdb_dir}", method: 'move'

    input:
    path(gtdb_dir)

    output:
    path("release*")
    path("*.msh")

    script:
    """
    wget https://data.ace.uq.edu.au/public/gtdb/data/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz
    tar xvzf gtdbtk_data.tar.gz
    """
}

process DOWNLOAD_GENOME_REF {
    input:
    val(accession)

    output:
    path("*.gff3")

    script:
    """
    datasets download genome accession $accession --include genome
    """
}

workflow  {

    
}
                