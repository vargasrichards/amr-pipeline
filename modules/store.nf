// ---------------------------------------------------------------------------------------------
// Retry guard for storeDir processes.
// Nextflow moves the output into storeDir with a plain `mv`, which cannot replace a non-empty directory. On shared
// storage the head node may not see a directory that a compute node has just moved there: the task is then retried
// ("Missing output file(s)"), and every retry used to fail with "mv: ... Directory not empty" until the run aborted.
//   previous attempt exited 0 and its copy is in the store -> keep that copy, nothing to do
//   anything else (e.g. killed while moving)               -> remove the leftover and provision again
// ---------------------------------------------------------------------------------------------
def storeRetryGuard(task, String name) {
    if( task.attempt == 1 )
        return ''
    def stored = "${file(task.storeDir.toString())}/${name}"
    def keep   = task.previousTrace?.exit == 0
    return keep
        ? "if [ -d '${stored}' ]; then echo 'already stored by the previous attempt: ${stored}' >&2; exit 0; fi"
        : "rm -rf '${stored}'"
}
