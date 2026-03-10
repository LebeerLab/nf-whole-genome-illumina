
process RGI {
    container "quay.io/biocontainers/rgi:6.0.3--pyha8f3691_0"
    conda "bioconda::rgi"
    publishDir "${params.OUTDIR}/${params.RUNNAME}/${id}", mode: 'copy'
	

    input:
    tuple val(id), path(assembly)
    path(amr_db)

    output:
    path("*_amr_hits.txt"), emit: amr
    path("versions.yml"), emit: versions

    script:
    def outf = id + "_amr_hits"
    """
    rgi load --card_json $amr_db --local
    rgi main \\
      -i $assembly \\
      -n $task.cpus \\
      -d wgs \\
      -o $outf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        rgi: \$(rgi main --version;)
    END_VERSIONS
    """

}

process RGI_UPDATE_DB {
    container null
    
    output:
    path("card.json"), emit: amr_db
    

    script:
    """
    wget https://card.mcmaster.ca/latest/data
    tar -xvf data ./card.json
    """
}


process AMR_FINDER_UPDATE_DB {
    container null
    conda "bioconda::ncbi-amrfinderplus"

    cpus 1

    output:
    path("amrdb/*.1"), emit: amr_db
    path("amrdb/latest/database_format_version.txt"), emit: db_ver

    script:
    """
    mkdir amrdb
    amrfinder_update --database amrdb
    """
}

process AMR_FINDER {
    container null
    conda "bioconda::ncbi-amrfinderplus"
    publishDir "${params.OUTDIR}/${params.RUNNAME}/${id}", mode: 'copy'

    cpus 4

    input:
    tuple val(id), path(assembly) 
    path(amr_db)

    output:
    path("*_amr_hits"), emit: amr
    path("versions.yml"), emit: versions
    script:
    def outf = id + "_amr_hits"
    """
    amrfinder \\
      --name $id \\
      --nucleotide $assembly/*.fna \\
      --database $amr_db \\
      --plus > $outf
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        amrfinder: \$(amrfinder --version;)
    END_VERSIONS    
    """
}

process AMR_FINDER_FROM_FILE {
    container null
    conda "bioconda::ncbi-amrfinderplus"
    publishDir "${params.OUTDIR}/${params.RUNNAME}/${id}", mode: 'copy'

    cpus 4

    input:
    tuple val(id), path(assembly) 
    path(amr_db)

    output:
    path("*_amr_hits"), emit: amr
    path("versions.yml"), emit: versions
    script:
    def outf = id + "_amr_hits"
    def ext = 
    """
    
    amrfinder \\
      --name $id \\
      --nucleotide $assembly \\
      --database $amr_db \\
      --plus > $outf
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        amrfinder: \$(amrfinder --version;)
    END_VERSIONS    
    """
}

process RESFINDER {

  container 'genomicepidemiology/resfinder:latest'
  publishDir "${params.OUTDIR}/${params.RUNNAME}/${id}", mode: 'copy'

  cpus 4

  input:
  tuple val(id), path(assembly), val(species)

  output:
  path("*_resfinder"), emit: amr
  path("versions.yml"), emit: versions

  script:
  def outf = assembly.baseName + "_resfinder"
  """
  resfinder -ifa $assembly -o $outf -s $species --acquired --point
  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        refinder: \$(amrfinder --version;)
  END_VERSIONS
  """

}


process HAMRONIZE_RGI {
  container 'docker.io/finlaymaguire/hamronization:latest'
  input:
  tuple val(version_rgi), val(version_rgi_db), path(rgi)
  output:
  path("rgi_res"), emit: report

  script:
  """
  hamronize rgi --input_file_name rgi_report \
  --reference_database_version $version_rgi_db \
  --analysis_software_version $version_rgi $rgi > rgi_res
  """

}

process HAMRONIZE_AMRFINDER {
  container 'docker.io/finlaymaguire/hamronization:latest'

  input:
  tuple val(version_amrfinder), val(version_amrfinder_db), path(amrfinder)
  output:
  path("amrfinder_res"), emit: report
  script:
  """
  hamronize amrfinderplus --input_file_name amrfinder_report \
  --reference_database_version $version_amrfinder_db \
  --analysis_software_version $version_amrfinder $amrfinder > amrfinder_res
  """
}


process HAMRONIZE {

  container 'docker.io/finlaymaguire/hamronization:latest'
  publishDir "${params.OUTDIR}/${params.RUNNAME}", mode: 'copy'

  input:
  path(reports)

  output:
  path("amr_summary.tsv"), emit: hamr
  path("versions.yml"), emit: versions

  script:
  """
  hamronize summarize -o amr_summary.tsv \
    -t tsv $reports
  
  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hamronize: \$(hamronize --version;)
  END_VERSIONS
  """

}


workflow search_amr_genes {

  take: 
  data

  main:

  ch_versions = Channel.empty()
  AMR_FINDER_UPDATE_DB()
  RGI_UPDATE_DB()

  rgi_db_version = RGI_UPDATE_DB.out.amr_db.first()
     .map{
       it.text.split("_version\":\"")[1].split("\"")[0] 
  }
  amrfinder_db_version = AMR_FINDER_UPDATE_DB.out.db_ver
    .map{ it.text.trim() }
  
  AMR_FINDER_FROM_FILE(data, AMR_FINDER_UPDATE_DB.out.amr_db)
  ch_versions = ch_versions.mix(
        AMR_FINDER_FROM_FILE.out.versions.first()
  )
  RGI(data, RGI_UPDATE_DB.out.amr_db)
  ch_versions = ch_versions.mix(
        RGI.out.versions.first()
  )

  rgi_version = RGI.out.versions.first()
      .map{
          it.text.split('rgi:')[1].trim()
      }
  amrfinder_version = AMR_FINDER_FROM_FILE.out.versions.first()
      .map{
         it.text.split('amrfinder:')[1].trim()
      }    


  rgi_amr = RGI.out.amr
    .combine(rgi_version)
    .combine(rgi_db_version)
    .map{ res, tool_ver, db_ver -> tuple(tool_ver, db_ver, res) }
    .branch{ tp ->
      empty: tp[2].countLines() <= 1
      has_amr: tp[2].countLines() > 1
    }

  amrfinder_amr = AMR_FINDER_FROM_FILE.out.amr
    .combine(amrfinder_version)
    .combine(amrfinder_db_version)
    .map{ res, tool_ver, db_ver -> tuple(tool_ver, db_ver, res) }
    .branch{ tp ->
      empty: tp[2].countLines() <= 1
      has_amr: tp[2].countLines() > 1
    }

  HAMRONIZE_AMRFINDER(
    amrfinder_amr.has_amr.collect()
  )

  HAMRONIZE_RGI(
    rgi_amr.has_amr.collect()
  )      

  all_hamronized = HAMRONIZE_RGI.out.report
      .mix(HAMRONIZE_AMRFINDER.out.report)
      .collect()

  HAMRONIZE(all_hamronized)
  ch_versions = ch_versions.mix(
        HAMRONIZE.out.versions.first()
  )


  emit:
        versions = ch_versions

}


workflow {

  def searchPath = file(launchDir) / params.outdir / params.runName / "*/assembly/" / "*.fna.gz"
  assemblies = Channel.fromPath(searchPath)
  assemblies_named = assemblies.map{it -> tuple(it.parent.parent.baseName, it)}

  search_amr_genes(assemblies_named)  

}
