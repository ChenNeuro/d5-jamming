#!/bin/bash
# OMA environment helper: proxy detection + speed test
echo "== proxy env =="
env | grep -i -E 'proxy' || echo "(none)"
echo "== git config =="
git config --global --get http.proxy || echo "(no git proxy)"
echo "== common proxy ports on localhost =="
for p in 7890 7897 10809 1080 8118 8888 33210; do
  (echo > /dev/tcp/127.0.0.1/$p) 2>/dev/null && echo "port $p OPEN"
done
echo "== Windows host IP (for host-side proxy) =="
cat /etc/resolv.conf | grep nameserver
echo "== speed test github (8s window) =="
curl -sS -o /dev/null -w 'speed: %{speed_download} bytes/s, downloaded: %{size_download}\n' --max-time 8 \
  https://codeload.github.com/lefttosolve2/open-math-agents/tar.gz/refs/heads/main || echo "curl failed"
echo "== speed test github raw (5s) =="
curl -sS -o /dev/null -w 'speed: %{speed_download} bytes/s\n' --max-time 5 \
  https://raw.githubusercontent.com/lefttosolve2/open-math-agents/main/README.md || echo "curl failed"
