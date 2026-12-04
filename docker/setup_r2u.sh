#!/bin/sh

set -e

# HACK: following the instructions with gpg etc only gives unhelpful errors, so we just download the sources file
wget https://raw.githubusercontent.com/eddelbuettel/r2u/refs/heads/master/docker/noble/build/r2u.sources
mv r2u.sources /etc/apt/sources.list.d/r2u.sources

cat > /etc/apt/sources.list.d/rapt.sources <<EOF
Types: deb
URIs: https://cornball-ai.github.io/rapt
Suites: resolute
Components: main
Trusted: yes
Enabled: yes
EOF

apt update && apt install -y rapt

echo 'R_LIBS=${R_LIBS}:/usr/lib/R/site-library' >> /usr/local/lib/R/etc/Renviron.site
echo 'rapt::enable()' >> /usr/local/lib/R/etc/Rprofile.site

cat > /etc/sudoers.d/rapt <<EOF
%users ALL=(root) NOPASSWD: /usr/bin/apt install -y r-cran-*
%users ALL=(root) NOPASSWD: /usr/bin/apt remove -y r-cran-*
%users ALL=(root) NOPASSWD: /usr/bin/apt install -y r-bioc-*
%users ALL=(root) NOPASSWD: /usr/bin/apt remove -y r-bioc-*
<<EOF
