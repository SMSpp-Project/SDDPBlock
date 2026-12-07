# --------------------------------------------------------------------------- #
#    Install StOpt for SDDPBlock, on Windows                                  #
#                                                                             #
#    The counterpart of install_stopt.sh, which installs nothing: on Windows  #
#    StOpt comes from vcpkg (the port stopt of the vcpkg.json of the          #
#    umbrella):                                                               #
#                                                                             #
#        .\install_stopt.ps1 [-Prefix <dir>] [-Version <ver>]                 #
#                            [-EnvFile <file>]                                #
#                                                                             #
#    It accepts the parameters common to the installers of the modules of     #
#    SMS++, which it does not use, and exits with 3.                          #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #
param(
    [string]$Prefix = "",
    [string]$Version = "",
    [int]$Jobs = 0,
    [string]$EnvFile = "",
    [string]$Backend = ""
)

# ----- BEGIN smspp installer helpers --------------------------------------- #
# The same in every tools/install_*.ps1 of the modules of SMS++, as the CI of #
# the umbrella checks: the version marker and the set-aside of an             #
# installation replaced. The common parameters are declared by param() at     #
# the top of each installer.                                                  #
# --------------------------------------------------------------------------- #

$ErrorActionPreference = "Stop"

# Whether the installation in $Root is not at the version $Version (or is not
# there at all): one made before this check has no .smspp-version, and it is
# taken as being at the version asked for
function Test-VersionDiffers
{
    param(
        [Parameter(Mandatory=$true)][string]$Root,
        [Parameter(Mandatory=$true)][string]$Version
    )

    if (-not (Test-Path $Root)) { return $true }
    $versionFile = Join-Path $Root ".smspp-version"
    if (-not (Test-Path $versionFile)) {
        Set-Content -Path $versionFile -Value $Version
        return $false
    }
    return ((Get-Content $versionFile -Raw).Trim() -ne $Version)
}

# Before an installation is made again, the old one is moved aside: it is
# removed once the new one is in place [see Set-InstalledVersion], and put
# back if the installation fails [see Restore-SetAside]
function Set-Aside
{
    param([Parameter(Mandatory=$true)][string]$Root)

    if (Test-Path $Root) {
        Remove-Item "$Root.old" -Recurse -Force -ErrorAction SilentlyContinue
        Move-Item -Path $Root -Destination "$Root.old"
    }
}

function Restore-SetAside
{
    param([Parameter(Mandatory=$true)][string]$Root)

    if (Test-Path "$Root.old") {
        Remove-Item $Root -Recurse -Force -ErrorAction SilentlyContinue
        Move-Item -Path "$Root.old" -Destination $Root
    }
}

# The version $Version of the installation just made in $Root, and the one
# it replaced removed
function Set-InstalledVersion
{
    param(
        [Parameter(Mandatory=$true)][string]$Root,
        [Parameter(Mandatory=$true)][string]$Version
    )

    if (Test-Path $Root) {
        Set-Content -Path (Join-Path $Root ".smspp-version") -Value $Version
    }
    Remove-Item "$Root.old" -Recurse -Force -ErrorAction SilentlyContinue
}

# Write KEY=VALUE into the env-file, if one is given: where the dependency
# is (<NAME>_ROOT), its libraries (LIBDIR) and its programs (BINDIR)
function Write-Env
{
    param([string]$Key, [string]$Value)

    if ($EnvFile) { Add-Content -Path $EnvFile -Value "$Key=$Value" }
}
# ----- END smspp installer helpers ----------------------------------------- #

Write-Host "On Windows, StOpt comes from vcpkg."
exit 3
