Option Explicit
Dim fs, shell, root, command
Set fs = CreateObject("Scripting.FileSystemObject")
Set shell = CreateObject("WScript.Shell")
root = fs.GetParentFolderName(WScript.ScriptFullName)
command = "powershell.exe -NoProfile -ExecutionPolicy Bypass -File " & Chr(34) & fs.BuildPath(root, "scripts\desktop_web.ps1") & Chr(34) & " -Stop"
On Error Resume Next
shell.Run command, 0, False
If Err.Number <> 0 Then
    MsgBox "Cannot start the SurfaceKit launcher. See README_WEB.md.", 16, "SurfaceKit Web"
End If
