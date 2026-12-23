using System;
using System.IO;
using System.Diagnostics;
using System.Windows.Forms;
class SpectraFitGUI {
    [STAThread]
    static int Main() {
        string folder = Path.Combine(AppDomain.CurrentDomain.BaseDirectory,"runtime");
        try {
            var start = new ProcessStartInfo(Path.Combine(folder,"pythonw.exe"), "-I -B ../app.py");
            start.WorkingDirectory = folder;
            start.UseShellExecute = false;
            start.EnvironmentVariables["TCL_LIBRARY"] = "tcl/tcl8.6";
            start.EnvironmentVariables["TK_LIBRARY"] = "tcl/tk8.6";
            using (var child=Process.Start(start)) {
                child.WaitForExit();
                if (child.ExitCode != 0) throw new Exception("Application exited with code "+child.ExitCode+". Keep the runtime folder and app.py beside the executable.");
            }
            return 0;
        } catch(Exception e) {
            MessageBox.Show(e.Message,"SpectraFit GUI");
            return 1;
        }
    }
}
