include { RGI_UPDATE_DB; RGI } from './main.nf' addParams(OUTDIR: "${params.outdir}", RUNNAME: "${params.runName}")


workflow {

   def searchPath = file(launchDir) / params.outdir / params.runName / "*/assembly/" / "*.fna.gz"
   assemblies = Channel.fromPath(searchPath)
   assemblies_named = assemblies.map{it -> tuple(it.parent.parent.baseName, it)}

   RGI_UPDATE_DB()
   RGI(assemblies_named, RGI_UPDATE_DB.out.amr_db)

   RGI.out.amr
        .collectFile(name: 'rgi_results.tsv', storeDir: params.outdir, keepHeader: true)

}
