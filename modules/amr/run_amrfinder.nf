include { AMR_FINDER_UPDATE_DB; AMR_FINDER_FROM_FILE } from './main.nf' addParams(OUTDIR: "${params.outdir}", RUNNAME: "${params.runName}")


workflow {

   def searchPath = file(launchDir) / params.outdir / params.runName / "*/assembly/" / "*.fna.gz"
   assemblies = Channel.fromPath(searchPath)
   assemblies_named = assemblies.map{it -> tuple(it.parent.parent.baseName, it)}

   AMR_FINDER_FROM_FILE(assemblies_named, file(params.amr_db))

   AMR_FINDER_FROM_FILE.out.amr
        .collectFile(name: 'amrfinder_results.tsv', storeDir: params.outdir, keepHeader: true)

}
