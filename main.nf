nextflow.enable.dsl=2
//Parameters declaration
params.in = ''
params.inputFolder = params.in
params.out = ''
params.outputFolder = params.out
params.t = '1'
params.threads = params.t
params.a = false
params.assembled=params.a
params.mqc = false
params.multiQC = params.mqc

//Imports of processes
include {singleQC} from './modules/qc.nf'

//Workflow declaration
workflow {

}