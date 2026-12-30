# Quality control reports of a whole study

If the data is organized in a [BIDS-like structure](../1_BIDSformat), the `ReportMaker` class creates an HTML report showing the same images for every subject, for example:

<img src="../../../img/ReportExample.png" height="150"/>

The script [Example4_MakeDataReport.m](Example4_MakeDataReport.m) creates a report with the T1-weighted image and the FA map of each subject. Each column of the report is added with `AddImage2Scan`; type `help ReportMaker.AddImage2Scan` for all options (view, animated GIF, multiple slices, colormap, overlay).

Open `Index.html` in the output folder to inspect the whole dataset. A 3D viewer based on [Papaya](http://ric.uthscsa.edu/mango/papaya.html) can also be embedded (`link_to_viewer = 1`). To use it, serve the report folder with a local web server, for example:

```bash
cd TestReport
python3 -m http.server
```

and open the address it prints in a browser.
