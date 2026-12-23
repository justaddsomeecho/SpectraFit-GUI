SpectraFit GUI  |  Windows x64

Extract the entire folder to a short path. Open SpectraFit GUI.exe and keep
app.py and runtime beside it. Python and the numerical libraries are included.

1. Data import
Open a UTF-8 comma-separated CSV with decimal points and no missing values.
The first header may be blank. Each remaining header is the spectrum index.
Example layout
    nm,001,Sample B
    450,17.4,19
    451,18.1,20
Check the unit after import. A blank heading defaults to nm. Conversion uses
x = 10000000 / wavelength and y = original intensity / x^2. The app sorts
rows by x and recalculates from the original CSV values on each change.
Changing units or loading another CSV clears all peaks and the preview.
Select Subtract fixed baseline to subtract each spectrum's own minimum
after any unit conversion. The minimum uses the full column and stays fixed
when the fit range changes. Both previews and all fits use the corrected
values. Toggling this option clears the preview but keeps peak settings
and the fit range. Uncheck it to restore the uncorrected intensities.
The option starts off for each new file. The source CSV stays unchanged.

2. Peak selector
The fit range defaults to the full axis. Enter Minimum and Maximum in
cm⁻¹ (or nm for unconverted wavelengths) and click Apply range or press
Enter. Both endpoints are included. Full range restores the original span.
Click Set limits to show the full spectrum with brown Min and Max lines.
Drag either line to adjust the range. The range always includes at least
two distinct x values. The lines stay visible through Fit preview and
Full range. Click Apply range to hide them, zoom in and resume peak
selection. Range lines are excluded from PNGs.
The interval controls the plot, new peak estimates, PNG preview and all
fits. Changing it clears the preview and preserves peak settings.
Check existing peak centers and bounds when narrowing the interval.
Data import continues to show the full dataset.

Select a spectrum and a model. Aim the red crosshair at a peak and
double-click the left mouse button. A single click leaves peaks unchanged.
The red numbers below the plot show the crosshair coordinates in the
displayed axis units. They follow the pointer even between measured points.
A red dot and its peak index (P1, P2, etc.) stay at the click across spectra until
you remove the peak. The vertical scale adjusts to keep the dot visible.
The dots, peak index labels and crosshair are excluded from PNG and SVG exports.
The click sets the center. The selected trace supplies the intensity and
half-height width estimate. With no crossings the app uses 1/8 of the x
span. Add peak also estimates bounds using an automatically chosen center.
Area starts with a lower bound of zero. You can edit all estimates.
Check the ranges for overlapping, noisy or truncated peaks before fitting.
Repeat to add components. Remove and add again to change a component type.
Fitted shows the selected spectrum's latest preview or batch values beside
Initial. Red values indicate a free parameter at its minimum or maximum.
A dash means there is no current fit for that spectrum.
Check Fix beside any parameter to hold its Initial value in the preview
and across all spectra. The Initial field stays editable. While checked,
the fit ignores the disabled bounds. Uncheck Fix to restore those bounds.
You can fix every parameter of a peak. Keep widths and their minima
positive. Constrain centers to separate peaks that might exchange positions.
Fit preview draws one curve per selected component. A double-click adds
one peak. The count lists peaks and backgrounds separately. For multiple
components, Show total fit is on by default. Uncheck it to hide the sum
without changing the fit. After Fit preview, use Export PNG for a raster
image or Export SVG for a scalable vector chart with editable text.
Export preview CSV saves one row for the selected spectrum with its index,
fitted values, standard errors (_SE), RMSE and status. Fixed parameters
and unavailable errors have blank _SE cells. Run Fit preview again after
changing the spectrum, fit range or peak settings.

For Gaussian, Lorentzian, Voigt and Pseudo-Voigt, area is the integrated
area of the full peak. Two models retain different units under the shared
area label. For ORCA Gaussian it gives the peak height, and for Constant
it gives the background level. The parameter rename preserves fit values.
Voigt uses fwhmv as a width input and exposes gamma separately. Pseudo-Voigt
uses fwhmg and fwhml. ORCA Gaussian uses standard deviation for width.
See https://anselmoo.github.io/SpectraFit/latest/doc/models/

3. Fitting results
Red text across an entire row marks a fit with a free parameter at its
minimum or maximum within numerical tolerance. The Status column lists
each affected parameter and limit. The summary counts each spectrum once,
separately from failed fits. Fixed parameters do not trigger warnings.
The CSV always includes Status, even when fitting errors are hidden.
Fit all spectra starts each column independently from the same settings,
using SpectraFit 1.4.2 profiles and SciPy bounded least squares within
the selected range.
Check Include fitting errors before or after fitting to show extra columns
in the table and CSV. RMSE is the root mean squared residual in intensity
units. Each _SE column gives an approximate one-standard-error uncertainty
in the corresponding parameter's units. These estimates use the local
Jacobian and residual variance, assuming independent, equal-variance noise.
They can be unreliable near bounds or with overlapping peaks. Blank _SE
cells indicate fixed or bound-limited parameters, a rank-deficient fit,
or insufficient residual degrees of freedom.
The preview does not overwrite initial values. Check the Status column and
inspect fits before interpreting results. Successful convergence alone does
not establish that a model describes the data well. Stopping keeps completed
rows. The table and Export CSV keep the last batch results even after
loading another file, editing peaks, changing settings or fitting a preview.
Starting a new Fit all spectra run replaces those results.
CSV preserves index text. Import the first column as text in spreadsheets
to retain leading zeros.

SpectraFit GUI uses peak functions from the original SpectraFit project.
https://github.com/Anselmoo/spectrafit
