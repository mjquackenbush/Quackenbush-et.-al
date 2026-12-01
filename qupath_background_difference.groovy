/*
 * Background difference for every channel, every cell (QuPath 0.4+).
 * For each cell and channel: "<channel> Background Difference" = cell mean intensity
 * minus the mean intensity in a 25 µm-diameter circle centred on the cell (2 µm per pixel).
 *
 * Run AFTER cell detection, on every image: Automate > Script editor > Run > Run for project.
 * Then save the images (File > Save) before exporting measurements.
 *
 * Notes
 * - Channel names come from the image, so the same script works for any panel.
 * - The 25 µm circle includes neighbouring cells: a small cell next to bright neighbours gets a
 *   negative value. The analysis notebook sets negatives to 0.
 * - Older versions of this script wrote "<channel>Background Difference" (no space); those columns
 *   are removed here so each image ends up with one consistent set.
 */
import static qupath.lib.scripting.QP.*
import static qupath.lib.gui.scripting.QPEx.*

selectCells()

// Mean intensity in a 25 µm circle around every cell, for every channel.
// If your image has more than 20 channels, add "channelN":true entries.
runPlugin('qupath.lib.algorithms.IntensityFeaturesPlugin',
'{"pixelSizeMicrons":2.0,"region":"CIRCLE","tileSizeMicrons":25.0,"channel1":true,"channel2":true,"channel3":true,"channel4":true,"channel5":true,"channel6":true,"channel7":true,"channel8":true,"channel9":true,"channel10":true,"channel11":true,"channel12":true,"channel13":true,"channel14":true,"channel15":true,"channel16":true,"channel17":true,"channel18":true,"channel19":true,"channel20":true,"doMean":true,"doStdDev":false,"doMinMax":false,"doHaralick":false,"haralickMin":NaN,"haralickMax":NaN,"haralickDistance":1,"haralickBins":32}')

def cells = getCellObjects()
if (cells.isEmpty()) {
    println "No cells found - run cell detection first."
    return
}

// Remove measurements written by an older version of this script (no space before "Background")
def oldNames = cells[0].getMeasurementList().getMeasurementNames()
    .findAll { it.endsWith("Background Difference") && !it.endsWith(" Background Difference") }
if (oldNames) {
    removeMeasurements(qupath.lib.objects.PathCellObject, oldNames as String[])
    println "Removed old measurements: " + oldNames
}

// Every channel that has a whole-cell mean
def channels = cells[0].getMeasurementList().getMeasurementNames()
    .findAll { it.endsWith(": Cell: Mean") }
    .collect { it.replace(": Cell: Mean", "") }

println "Calculating background difference for:"
channels.each { println "  " + it }

cells.each { cell ->
    channels.each { ch ->
        def cellMean = cell.measurements["${ch}: Cell: Mean"]
        def bgMean = cell.measurements["Circle: Diameter 25.0 µm: 2.00 µm per pixel: ${ch}: Mean"]
        if (cellMean != null && bgMean != null) {
            cell.measurements["${ch} Background Difference"] = cellMean - bgMean
        }
    }
}

fireHierarchyUpdate()
println "Finished!"
