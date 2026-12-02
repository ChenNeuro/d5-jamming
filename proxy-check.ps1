Get-NetTCPConnection -State Listen | Where-Object { $_.LocalPort -in 7890,7897,1080,8080,8118,8888,10809,33210,7891,2080 } | Select-Object LocalAddress,LocalPort,OwningProcess | Format-Table
Write-Output '---proxy-procs---'
Get-Process | Where-Object { $_.Name -match 'clash|v2ray|xray|sing-box|shadowsocks|nekoray|proxy|surge|mihomo' } | Select-Object Name,Id
Write-Output '---win-proxy-settings---'
Get-ItemProperty 'HKCU:\Software\Microsoft\Windows\CurrentVersion\Internet Settings' | Select-Object ProxyEnable,ProxyServer
