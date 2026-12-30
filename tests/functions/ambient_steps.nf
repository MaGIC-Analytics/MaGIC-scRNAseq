//
// Every ambient-RNA step that resolveAmbient() can give, for ambient_steps.nf.test: one line per
// method, chemistry and whether the capture has an unfiltered object
//

include { resolveAmbient } from '../../subworkflows/local/utils_nfcore_scrnaseq_pipeline/main'

workflow AMBIENT_STEPS {

    take:
    chemistries // list of chemistries

    main:
    def methods = [ 'auto', 'cellbender', 'soupx', 'decontx', 'none' ]
    def lines = methods.collectMany { method ->
        chemistries.collectMany { chemistry ->
            [ true, false ].collect { has_unfiltered ->
                def step = resolveAmbient(method, chemistry, has_unfiltered)
                "${method} ${chemistry} ${has_unfiltered ? 'unfiltered' : 'filtered_only'}: ${step.method}${step.reason ? ' ' + step.reason : ''}".toString()
            }
        }
    }

    emit:
    steps = channel.fromList(lines)
}
