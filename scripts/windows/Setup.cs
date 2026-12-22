// Built with the Windows .NET Framework compiler. The archive is an embedded
// resource, so setup needs no shell, Python installation or internet access.
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Drawing;
using System.IO;
using System.IO.Compression;
using System.Reflection;
using System.Security.Cryptography;
using System.Threading;
using System.Threading.Tasks;
using System.Windows.Forms;

[assembly: AssemblyTitle("SurfaceKit Web 安装程序")]
[assembly: AssemblyProduct("SurfaceKit Web")]
[assembly: AssemblyVersion(Release.Version + ".2")]

class Setup : Form {
    const string Title = "SurfaceKit Web";
    static string root = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "SurfaceKitWeb");
    static string desktop = Environment.GetFolderPath(Environment.SpecialFolder.DesktopDirectory);
    static string menu = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.Programs), Title);
    static string Python { get { return Path.Combine(root, @"runtime\pythonw.exe"); } }
    static string Arguments { get { return "-B \"" + Path.Combine(root, @"scripts\launch_web.pyw") + "\""; } }
    static string marker { get { return Path.Combine(root, "files.sha256"); } }
    static string log { get { return Path.Combine(Path.GetDirectoryName(root), "SurfaceKitWeb-setup.log"); } }
    bool busy;
    Label status = new Label { Left = 28, Top = 111, Width = 495, Height = 60 };
    ProgressBar progress = new ProgressBar { Left = 30, Top = 180, Width = 490, Height = 10 };
    Button install = new Button { Text = "安装", Left = 399, Top = 214, Width = 121, Height = 38 };
    CheckBox launch = new CheckBox { Text = "安装后打开 SurfaceKit Web", Left = 30, Top = 220, Width = 290, Checked = true };

    Setup() {
        Text = Title + " 安装程序";
        Icon = Icon.ExtractAssociatedIcon(Application.ExecutablePath);
        Font = new Font("Microsoft YaHei UI", 10);
        AutoScaleDimensions = new SizeF(96F, 96F);
        AutoScaleMode = AutoScaleMode.Dpi;
        BackColor = Color.White;
        ClientSize = new Size(550, 276);
        FormBorderStyle = FormBorderStyle.FixedDialog;
        MaximizeBox = false;
        StartPosition = FormStartPosition.CenterScreen;
        Color green = Color.FromArgb(23, 111, 99);
        Controls.Add(new Label { Text = Title, ForeColor = green, Font = new Font(Font.FontFamily, 20, FontStyle.Bold),
            Left = 25, Top = 19, Height = 45, Width = 485 });
        Controls.Add(new Label { Text = "离线安装  ·  v" + Release.Version + " R2  ·  Windows x64  ·  仅当前用户",
            Left = 28, Top = 69, Width = 495, Height = 31 });
        status.Text = "将安装网页、Python 和计算依赖，并创建桌面快捷方式。\r\n" + root;
        if (File.Exists(marker)) {
            install.Text = "重新安装";
            status.Text = "请先保存草稿，并从开始菜单停止 SurfaceKit Web。\r\n重装会保留服务器和项目登记。";
        }
        install.BackColor = green;
        install.ForeColor = Color.White;
        install.FlatStyle = FlatStyle.Flat;
        Controls.AddRange(new Control[] {status, progress, install, launch});
        AcceptButton = install;
        FormClosing += (s, e) => { e.Cancel = busy; };
        install.Click += async (s, e) => {
            busy = true;
            install.Enabled = launch.Enabled = false;
            try {
                await Task.Run(() => Install((n, str) => BeginInvoke(new Action(() => {
                    progress.Value = n;
                    status.Text = str;
                }))));
                busy = false;
                progress.Value = 100;
                if (launch.Checked) {
                    Process.Start(new ProcessStartInfo(Python, Arguments) { WorkingDirectory = root });
                } else {
                    MessageBox.Show(this, "安装完成。双击桌面上的 SurfaceKit Web 即可打开。", Title);
                }
                Close();
            } catch (Exception ex) {
                busy = false;
                status.Text = "请检查安装日志后重试。\r\n" + log;
                Error(ex);
                MessageBox.Show(this, ex.Message + "\r\n\r\n日志位置\r\n" + log, Title, MessageBoxButtons.OK, MessageBoxIcon.Error);
                install.Enabled = launch.Enabled = true;
            }
        };
    }

    static void Error(Exception ex) {
        try { File.WriteAllText(log, ex.ToString()); } catch (IOException) {}
    }

    static void Check(string stage) {
        var info = new ProcessStartInfo(Path.Combine(stage, @"runtime\python.exe"), @"-B scripts\check_install.py") {
            WorkingDirectory = stage, CreateNoWindow = true, UseShellExecute = false, RedirectStandardError = true
        };
        using (var proc = Process.Start(info)) {
            var errors = proc.StandardError.ReadToEndAsync();
            if (!proc.WaitForExit(180000)) {
                proc.Kill();
                throw new Exception("安装自检超时，请检查磁盘空间和系统环境。");
            }
            if (proc.ExitCode != 0)
                throw new Exception("安装自检未通过，退出码 " + proc.ExitCode, new Exception(errors.Result));
        }
    }

    static void Shortcut(string directory, string name, string target, string args) {
        Directory.CreateDirectory(directory);
        dynamic shell = Activator.CreateInstance(Type.GetTypeFromProgID("WScript.Shell"));
        for (int i = 1; i < 100; i++) {
            string file = Path.Combine(directory, name + (i == 1 ? "" : " (" + i + ")") + ".lnk");
            dynamic link = shell.CreateShortcut(file);
            if (File.Exists(file) && !String.Equals((string)link.TargetPath, target, StringComparison.OrdinalIgnoreCase)) continue;
            link.TargetPath = target;
            link.Arguments = args;
            link.WorkingDirectory = root;
            link.IconLocation = Path.Combine(root, "SurfaceKit.ico") + ",0";
            link.Save();
            return;
        }
        throw new IOException("无法创建快捷方式，请检查桌面目录。");
    }

    static void MoveItem(string from, string to) {
        if (Directory.Exists(from)) Directory.Move(from, to);
        else File.Move(from, to);
    }

    // Switch only packaged top-level items. User state lives in .surfacekit-web,
    // which is never moved. Roll back if a file is in use during an upgrade.
    static void Publish(string stage) {
        Directory.CreateDirectory(root);
        string backup = stage + "-old";
        var moves = new Stack<Tuple<string,string>>();
        bool upgrade = File.Exists(marker);
        Directory.CreateDirectory(backup);
        try {
            foreach (string item in Directory.GetFileSystemEntries(stage)) {
                string name = Path.GetFileName(item);
                string dest = Path.Combine(root, name);
                if (Directory.Exists(dest) || File.Exists(dest)) {
                    if (!upgrade || (File.GetAttributes(dest) & FileAttributes.ReparsePoint) != 0)
                        throw new IOException("安装目录已有同名文件，请先备份并移走该文件。\r\n" + dest);
                    string old = Path.Combine(backup, name);
                    MoveItem(dest, old);
                    moves.Push(Tuple.Create(old, dest));
                }
                MoveItem(item, dest);
                moves.Push(Tuple.Create(dest, item));
            }
        } catch {
            while (moves.Count > 0) {
                var m = moves.Pop();
                MoveItem(m.Item1, m.Item2);
            }
            throw;
        }
        // A cleanup failure should leave a backup, not interrupt shortcut creation.
        try { CleanBackup(backup); }
        catch (IOException) {}
        catch (UnauthorizedAccessException) {}
    }

    static void CleanBackup(string backup) {
        // Preserve untracked files and never follow a directory junction.
        string oldManifest = Path.Combine(backup, "files.sha256");
        if (File.Exists(oldManifest)) {
            var hashes = new Dictionary<string,string>(StringComparer.OrdinalIgnoreCase);
            foreach (string line in File.ReadLines(oldManifest)) {
                if (line.Length < 67) continue;
                hashes[line.Substring(66).Replace('/', '\\')] = line.Substring(0,64);
            }
            CleanDirectory(backup, backup, hashes);
            File.Delete(oldManifest);
        }
        if (Directory.GetFileSystemEntries(backup).Length == 0) Directory.Delete(backup);
    }

    static void CleanDirectory(string backup, string directory, Dictionary<string,string> hashes) {
        foreach (string file in Directory.GetFileSystemEntries(directory)) {
            var attributes = File.GetAttributes(file);
            if ((attributes & FileAttributes.ReparsePoint) != 0) continue;
            if ((attributes & FileAttributes.Directory) != 0) {
                CleanDirectory(backup, file, hashes);
                if (Directory.GetFileSystemEntries(file).Length == 0) Directory.Delete(file);
            } else {
                string hash;
                if (!hashes.TryGetValue(file.Substring(backup.Length + 1), out hash)) continue;
                using (var sha = SHA256.Create())
                using (var stream = File.OpenRead(file))
                    if (Hex(sha.ComputeHash(stream)) != hash) continue;
                File.Delete(file);
            }
        }
    }

    static string Hex(byte[] hash) { return BitConverter.ToString(hash).Replace("-", "").ToLowerInvariant(); }
    static void Install(Action<int,string> report) {
        string stage = root + "-" + Guid.NewGuid().ToString("N").Substring(0, 10);
        foreach (var proc in Process.GetProcessesByName("pythonw")) {
            try {
                if (String.Equals(proc.MainModule.FileName, Python, StringComparison.OrdinalIgnoreCase))
                    throw new IOException("请先保存草稿，并从开始菜单点击「停止 SurfaceKit Web」，再重新安装。");
            } catch (System.ComponentModel.Win32Exception) {} catch (InvalidOperationException) {}
            finally { proc.Dispose(); }
        }
        report(1, "正在核对安装文件…");
        using (var data = Assembly.GetExecutingAssembly().GetManifestResourceStream("payload"))
        using (var sha = SHA256.Create()) {
            if (Hex(sha.ComputeHash(data)) != Release.Sha) throw new IOException("安装包校验失败，请重新复制完整的安装文件。");
            data.Position = 0;
            Directory.CreateDirectory(stage);
            try {
                using (var zip = new ZipArchive(data, ZipArchiveMode.Read)) {
                    int i = 0, count = zip.Entries.Count;
                    foreach (var entry in zip.Entries) {
                        string dest = Path.GetFullPath(Path.Combine(stage, entry.FullName));
                        if (!dest.StartsWith(stage + "\\", StringComparison.OrdinalIgnoreCase)) throw new InvalidDataException();
                        Directory.CreateDirectory(Path.GetDirectoryName(dest));
                        using (var input = entry.Open())
                        using (var output = new FileStream(dest, FileMode.CreateNew, FileAccess.Write))
                            input.CopyTo(output);
                        if (++i % 100 == 0) report(5 + i * 82 / count, "正在安装 SurfaceKit 和运行依赖…\r\n" + i + " / " + count);
                    }
                }
                report(88, "正在验证 SSH、科学计算库和网页功能，首次加载可能需要一些时间…");
                Check(stage);
                report(94, "正在配置工作台…");
                Publish(stage);
            } finally {
                if (Directory.Exists(stage)) Directory.Delete(stage, true);
            }
        }
        report(98, "正在创建桌面和开始菜单快捷方式…");
        Shortcut(desktop, Title, Python, Arguments);
        Shortcut(menu, Title, Python, Arguments);
        Shortcut(menu, "停止 SurfaceKit Web", Python, Arguments + " --stop");
        Shortcut(menu, "安装指引", Path.Combine(root, "Guide.txt"), "");
    }

    [STAThread]
    static int Main(string[] args) {
        if (args.Length == 1 && args[0] == "--test-install") {
            // Exercise installation and actual .lnk creation in a new sandbox.
            string test = Path.Combine(Environment.CurrentDirectory, "安装测试 " + Guid.NewGuid().ToString("N").Substring(0, 8));
            Directory.CreateDirectory(test);
            root = Path.Combine(test, "SurfaceKitWeb");
            desktop = Path.Combine(test, "Desktop");
            menu = Path.Combine(test, "Programs");
            try { Install((n, str) => {}); return 0; }
            catch (Exception ex) { Error(ex); return 1; }
        }
        using (var mutex = new Mutex(false, @"Local\SurfaceKitWebInstaller")) {
            try { if (!mutex.WaitOne(0)) return 1; }
            catch (AbandonedMutexException) { /* A previous installer was interrupted. */ }
            Application.EnableVisualStyles();
            Application.SetCompatibleTextRenderingDefault(false);
            Application.Run(new Setup());
            return 0;
        }
    }
}
