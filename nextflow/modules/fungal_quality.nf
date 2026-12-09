def fungalQuality(report, minCompleteness, maxContamination) {
    def lines = report.readLines().findAll { it.trim() }
    if (lines.size() != 2) error "[OUTPUT ERROR] Expected one EukCC result in '${report}'."
    def columns = lines.first().split('\t', -1).toList()
    def values = lines.last().split('\t', -1).toList()
    if (!columns.containsAll(['completeness', 'contamination']) || columns.size() != values.size()) {
        error "[OUTPUT ERROR] Malformed EukCC quality fields in '${report}'."
    }
    def fields = [columns, values].transpose().collectEntries()
    def numeric = ['completeness', 'contamination'].collect { name ->
        def value = fields[name].trim()
        if (value in ['', 'NA', 'N/A', 'None']) return null
        if (!value.isBigDecimal() || value.toBigDecimal() < 0 || (name == 'completeness' && value.toBigDecimal() > 100)) {
            error "[OUTPUT ERROR] Invalid EukCC ${name} '${value}' in '${report}'."
        }
        value.toBigDecimal()
    }
    def fungal = (fields.ncbi_lng ?: '').tokenize('-;,|: /').contains('4751') ||
        (fields.ncbi_lng_names ?: '').toLowerCase(Locale.ROOT).tokenize('-;,|: /').contains('fungi')
    def state = numeric.contains(null) ? 'no_estimate' : (!fungal ? 'fungal_lineage_unconfirmed' :
        (numeric[0] >= minCompleteness.toString().toBigDecimal() &&
         numeric[1] <= maxContamination.toString().toBigDecimal() ? 'passed_threshold' : 'below_quality_gate'))
    return [state: state, fungal: fungal, comp: numeric[0] == null ? 'NA' : numeric[0],
        cont: numeric[1] == null ? 'NA' : numeric[1]]
}
