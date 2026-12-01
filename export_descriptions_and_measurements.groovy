import static qupath.lib.scripting.QP.*
import static qupath.lib.gui.scripting.QPEx.*
import qupath.lib.objects.PathAnnotationObject
import qupath.lib.measurements.MeasurementList

// ---- CONFIG ----
def outputDir = buildFilePath(PROJECT_BASE_DIR, 'annotation_export')
mkdirs(outputDir)
def outputFile = buildFilePath(outputDir, 'all_annotations.csv')

def project = getProject()
def entries = project.getImageList()

def allRows = []
def measurementNamesSet = new LinkedHashSet<String>()
def parsedFieldNamesSet = new LinkedHashSet<String>()

def parseDescription = { String desc ->
    def map = [:]
    if (desc == null || desc.trim().isEmpty()) return map
    def parts = desc.split(/[;\n]+/)
    for (p in parts) {
        def kv = p.split(':', 2)
        if (kv.length == 2) {
            def key = kv[0].trim()
            def value = kv[1].trim()
            if (key) map[key] = value
        }
    }
    return map
}

for (entry in entries) {
    def imageName = entry.getImageName()
    def description = entry.getDescription() ?: ''
    def parsedFields = parseDescription(description)
    parsedFieldNamesSet.addAll(parsedFields.keySet())

    print "Processing: ${imageName}"

    def imageData
    try {
        imageData = entry.readImageData()
    } catch (Exception e) {
        print "  Could not open ${imageName}: ${e.getMessage()}"
        continue
    }

    def hierarchy = imageData.getHierarchy()
    def annotations = hierarchy.getAnnotationObjects()
    def cal = imageData.getServer().getPixelCalibration()

    for (annotation in annotations) {
        def row = [:]
        row['Image'] = imageName
        row['Description'] = description
        row.putAll(parsedFields)

        row['Class'] = annotation.getPathClass()?.toString() ?: ''
        row['Name'] = annotation.getName() ?: ''
        def roi = annotation.getROI()
        row['ROI_type'] = roi?.getRoiName() ?: ''
        row['Area_um2'] = (roi != null && cal.hasPixelSizeMicrons()) ?
                roi.getScaledArea(cal.getPixelWidthMicrons(), cal.getPixelHeightMicrons()) : ''
        row['Perimeter_um'] = (roi != null && cal.hasPixelSizeMicrons()) ?
                roi.getScaledLength(cal.getPixelWidthMicrons(), cal.getPixelHeightMicrons()) : ''

        // Grab all numeric measurements (v0.6.0+ API)
        def ml = annotation.getMeasurementList()
        for (measurement in ml.getMeasurements()) {
            def name = measurement.getName()
            def value = measurement.getValue()
            measurementNamesSet.add(name)
            row[name] = value
        }

        allRows << row
    }

    imageData.getServer().close()
}

def parsedFieldNames = parsedFieldNamesSet as List
def measurementNames = measurementNamesSet as List
def header = ['Image', 'Description'] + parsedFieldNames +
             ['Class', 'Name', 'ROI_type', 'Area_um2', 'Perimeter_um'] + measurementNames

new File(outputFile).withPrintWriter { pw ->
    pw.println(header.collect { '"' + it.replace('"','""') + '"' }.join(','))
    for (row in allRows) {
        def line = header.collect { key ->
            def v = row.containsKey(key) ? row[key] : ''
            '"' + v.toString().replace('"','""') + '"'
        }
        pw.println(line.join(','))
    }
}

print "Done. Exported ${allRows.size()} annotations from ${entries.size()} images to:"
print outputFile