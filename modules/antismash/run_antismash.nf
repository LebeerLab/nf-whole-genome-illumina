params.gbff = "${launchDir}/results/run01/*/annotation/*.gbff.gz"


include { ANTISMASH_GUNZIPPED } from './main.nf' addParams(OUTDIR: "${params.outdir}", RUNNAME: "${params.runName}")

workflow {

    gbffdir = channel.fromPath(params.gbff)
    gbff = gbffdir.map { tuple(file(it).getBaseName().split(".gbff")[0], it ) } 
    ANTISMASH_GUNZIPPED(gbff)
}
