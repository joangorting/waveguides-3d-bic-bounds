import AppKit
import PDFKit

let input = URL(fileURLWithPath: CommandLine.arguments[1])
let dir = URL(fileURLWithPath: CommandLine.arguments[2])
guard let doc = PDFDocument(url: input), doc.pageCount == 11 else { exit(2) }
var text = ""
for index in 0..<doc.pageCount {
    guard let page = doc.page(at: index), let body = page.string, body.count > 2000 else { exit(2) }
    text += body
    let img = page.thumbnail(of: NSSize(width: 825, height: 1167), for: .mediaBox)
    guard let data = img.tiffRepresentation, let rep = NSBitmapImageRep(data: data),
          let png = rep.representation(using: .png, properties: [:]),
          rep.pixelsWide >= 800, rep.pixelsHigh >= 1100 else { exit(2) }
    try png.write(to: dir.appendingPathComponent("p\(index+1).png"))
    print("PDFKit rendered", index + 1, body.count, "characters")
}
let words = text.components(separatedBy: .whitespacesAndNewlines).joined()
for phrase in [
    "AndersHoulberg", "AuthorandAI-UseDisclosure", "0009-0001-5943-3957",
    "anders@ainders.dk", "AindersMathLab,Copenhagen",
    "0.659606362", "0.659606378", "3.716481571", "3.716481718",
    "0.929120392", "0.929120430", "1.2801789", "1.2801833",
    "4.575072", "4.575266", "6.861057", "6.861243",
    "12.634859", "12.634903", "45.15415", "45.15607", "67.71592", "67.71776",
    "7.395958", "6.892554", "9.256004", "8.839412",
    "core_2d_subspace_exclusion",
    "10.1051/m2an/2023082", "10.1090/spmj/1444", "10.1016/j.jfa.2021.109071"
] {
    guard words.contains(phrase) else {
        fputs("MISSING PHRASE: \(phrase)\n", stderr)
        exit(3)
    }
}
print("PDFKit text and page check passed for", doc.pageCount, "pages")
