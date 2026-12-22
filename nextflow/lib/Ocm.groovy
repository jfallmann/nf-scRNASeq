/**
 * 10x On-Chip Multiplexing (OCM) helpers.
 *
 * An OCM GEM well carries up to four samples, each tagged with one OCM barcode (OB1-OB4) that is
 * part of the cell barcode. In the samplesheet every sample of a pool lists the same pooled GEX
 * FASTQ files and its own OCM barcode id in the optional OCM column. The pooled GEX library is
 * mapped once (as a "pool") and split back into the member samples afterwards.
 */
class Ocm {

    static final int MAX_ID_LENGTH = 64
    private static final String POOL_PREFIX = 'OCMpool-'

    /** The sample id used throughout main.nf: SampleName_Condition_Replicate, "_" inside a field replaced by "-". */
    static String sampleId(Map row) {
        return row.SampleName.toString().replaceAll('_', '-') + '_' + row.Condition.toString().replaceAll('_', '-') + '_' + row.Replicate.toString().replaceAll('_', '-')
    }

    static String ocmId(Map row) {
        def value = row.containsKey('OCM') ? row.OCM?.toString()?.trim() : null
        if (value == null || value.isEmpty() || value.equalsIgnoreCase('NA')) {
            return null
        }
        return value.toUpperCase()
    }

    static String libraryType(Map row) {
        def text = row.LibraryType?.toString()?.trim()
        if (text?.equalsIgnoreCase('gex')) return 'GEX'
        if (text?.equalsIgnoreCase('cellranger')) return 'CellRanger'
        return text
    }

    /**
     * Group the OCM samples of a samplesheet into pools.
     *
     * Returns [pools: [poolName: [name, chemistry, lists, members: [[id, ocm, cellNumber]], cellNumber]],
     *          sampleToPool: [sampleId: poolName]]
     * Pools are keyed by the set of GEX R1 files, named after the first GEX R1 file of the pool and
     * ordered by that file set, so names stay stable across reruns of the same samplesheet.
     */
    static Map plan(List rows, Map params) {
        def samples = new LinkedHashMap()
        def allIds = new HashSet()
        rows.each { Map row ->
            def id = sampleId(row)
            allIds << id
            def resolved = Chemistry.resolve(row.Chemistry, params)
            def ocm = ocmId(row)
            if (!Chemistry.isOcm(resolved)) {
                if (ocm != null) {
                    throw new IllegalArgumentException("sample ${id} has OCM barcode ${ocm} but chemistry '${row.Chemistry}' is not an OCM chemistry")
                }
                return
            }
            if (ocm == null) {
                throw new IllegalArgumentException("sample ${id} uses the OCM chemistry ${resolved.name} but has no OCM barcode id in the OCM column")
            }
            if (!resolved.ocm.containsKey(ocm)) {
                throw new IllegalArgumentException("sample ${id}: OCM barcode ${ocm} is not defined for chemistry ${resolved.name}, defined are ${resolved.ocm.keySet().join(', ')}")
            }
            def sample = samples[id]
            if (sample == null) {
                sample = [id: id, ocm: ocm, chemistry: resolved.name, lists: resolved.ocm, cellNumber: null, gex: []]
                samples[id] = sample
            }
            if (sample.ocm != ocm) {
                throw new IllegalArgumentException("sample ${id} mixes OCM barcodes ${sample.ocm} and ${ocm}")
            }
            if (sample.chemistry != resolved.name) {
                throw new IllegalArgumentException("sample ${id} mixes chemistries ${sample.chemistry} and ${resolved.name}")
            }
            if (libraryType(row) == 'CellRanger') {
                throw new IllegalArgumentException("sample ${id}: precomputed CellRanger libraries are not supported for OCM pools, list the pooled GEX FASTQs with LibraryType GEX")
            }
            if (libraryType(row) == 'GEX') {
                def r1 = row.R1.toString()
                if (!r1.endsWith('.fastq.gz')) {
                    throw new IllegalArgumentException("sample ${id}: OCM GEX libraries need FASTQ input, precomputed data ('${r1}') is not supported")
                }
                sample.gex << [lane: row.Lane.toString().trim().toInteger(), r1: r1]
                sample.cellNumber = row.CellNumber?.toString()?.trim()
            }
        }

        def byFiles = new LinkedHashMap()
        def poolOfFile = [:]
        samples.values().each { sample ->
            if (sample.gex.isEmpty()) {
                throw new IllegalArgumentException("OCM sample ${sample.id} has no GEX library")
            }
            def files = sample.gex.collect { it.r1 }.unique().sort()
            def key = files.join('\n')
            files.each { r1 ->
                def other = poolOfFile.get(r1)
                if (other != null && other != key) {
                    throw new IllegalArgumentException("GEX FASTQ ${r1} is shared by OCM samples that list different GEX files, all samples of an OCM pool must list the same files")
                }
                poolOfFile[r1] = key
            }
            if (!byFiles.containsKey(key)) {
                byFiles[key] = []
            }
            byFiles[key] << sample
        }

        def pools = new LinkedHashMap()
        def sampleToPool = new LinkedHashMap()
        def used = new HashSet(allIds)
        byFiles.keySet().sort().each { key ->
            def members = byFiles[key].sort { a, b -> ocmIndex(a.ocm) <=> ocmIndex(b.ocm) }
            def seen = [:]
            members.each { sample ->
                if (seen.containsKey(sample.ocm)) {
                    throw new IllegalArgumentException("samples ${seen[sample.ocm]} and ${sample.id} share OCM barcode ${sample.ocm} in the same OCM pool")
                }
                seen[sample.ocm] = sample.id
                if (sample.chemistry != members[0].chemistry) {
                    throw new IllegalArgumentException("OCM pool of ${members[0].id} mixes chemistries ${members[0].chemistry} and ${sample.chemistry}")
                }
            }
            def lead = members[0]
            def firstR1 = lead.gex.sort { a, b -> (a.lane <=> b.lane) ?: (a.r1 <=> b.r1) }[0].r1
            def name = uniqueName(POOL_PREFIX + stem(firstR1), used)
            pools[name] = [
                name      : name,
                chemistry : lead.chemistry,
                lists     : lead.lists,
                lead      : lead.id,
                members   : members.collect { [id: it.id, ocm: it.ocm, cellNumber: it.cellNumber] },
                cellNumber: totalCells(members.collect { it.cellNumber })
            ]
            members.each { sampleToPool[it.id] = name }
        }
        return [pools: pools, sampleToPool: sampleToPool]
    }

    /** Pooled expected cell number for STARsolo: the sum of all members, NA if any member is NA. */
    static String totalCells(List values) {
        def total = 0
        for (value in values) {
            def text = value?.toString()?.trim()?.replace('!', '')
            if (text == null || text.isEmpty() || !(text ==~ /[0-9]+/)) {
                return 'NA'
            }
            total += text.toInteger()
        }
        return total.toString()
    }

    /** Cell Ranger restricts sample and run ids to [A-Za-z0-9_-], at most 64 characters. */
    static void checkCellrangerIds(Map plan) {
        def ids = plan.pools.keySet() + plan.sampleToPool.keySet()
        ids.each { id ->
            if (!(id ==~ /[A-Za-z0-9_-]+/) || id.length() > MAX_ID_LENGTH) {
                throw new IllegalArgumentException("'${id}' is not a valid Cell Ranger sample id (only A-Z, a-z, 0-9, '_' and '-', at most ${MAX_ID_LENGTH} characters), rename the sample in the samplesheet")
            }
        }
    }

    /** The [samples] section of a Cell Ranger multi config for the members of a pool. */
    static String multiSamplesSection(List members) {
        def parsed = members.collect { member ->
            def text = member.cellNumber?.toString()?.trim()
            def expect = ''
            def force = ''
            if (text && !text.equalsIgnoreCase('NA')) {
                def number = text.replace('!', '')
                if (!(number ==~ /[0-9]+/)) {
                    throw new IllegalArgumentException("sample ${member.id}: cell number '${text}' must be a number, number! or NA")
                }
                if (text.endsWith('!')) {
                    force = number
                } else {
                    expect = number
                }
            }
            [id: member.id, ocm: member.ocm, expect: expect, force: force]
        }
        def header = ['sample_id', 'ocm_barcode_ids']
        def withExpect = parsed.any { it.expect }
        def withForce = parsed.any { it.force }
        if (withExpect) header << 'expect_cells'
        if (withForce) header << 'force_cells'
        def lines = ['[samples]', header.join(',')]
        parsed.each { row ->
            def fields = [row.id, row.ocm]
            if (withExpect) fields << row.expect
            if (withForce) fields << row.force
            lines << fields.join(',')
        }
        return lines.join('\n')
    }

    static int ocmIndex(String ocm) {
        return ocm.substring(2).toInteger()
    }

    /** Library name of a FASTQ: file name without .fastq.gz and without the Illumina _S1_L001_R1_001 style suffix. */
    static String stem(String r1) {
        def name = new File(r1).getName().replaceAll(/\.(fastq|fq)(\.gz)?$/, '')
        name = name.replaceAll(/(_S[0-9]+)?(_L[0-9]{3})?_R1(_[0-9]{3})?$/, '').replaceAll(/[._]R1$/, '')
        name = name.replaceAll(/[^A-Za-z0-9_-]/, '-')
        return name ?: 'pool'
    }

    private static String uniqueName(String base, Set used) {
        def limit = MAX_ID_LENGTH - 3
        def name = base.length() > limit ? base.substring(0, limit) : base
        def candidate = name
        def counter = 2
        while (used.contains(candidate)) {
            candidate = "${name}-${counter}"
            counter++
        }
        used << candidate
        return candidate
    }
}
