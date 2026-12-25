# README_IMAGES.md

IVSG template: README_IMAGES v1.2 (2026-12-16)

This folder keeps the images that the README and the documents in `Documents/` use. Nothing else goes here: no scratch pictures, no test output.

## Names: after the image's use, never a work item

- **For a document:** `<DocTopic>_<what>.<ext>`, where `<DocTopic>` is the document's name without `Documentation_PointToPointAssociation_`. Example: `DemoExplanation_pairPoints_lastPanel.png`.
- **For the README:** named after the function it shows, for example `fcn_Points_pairXYdata_Ex1.jpg`.

## Linking and size

Link an image by a relative path from the document, for example:

    ![The pairs](../Images/DemoExplanation_pairPoints_lastPanel.png)

Keep each image small. Every file must stay under the repo's 20 MB limit.
