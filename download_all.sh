#!/usr/bin/env bash
# 多领域核心算法封装包 v2026.12：一键下载
# 用法：./download_all.sh [编号…]      默认下载全部（01–09）
#       例：./download_all.sh 02 03
# 依赖：bash、curl、sha256sum
# 支持断点续传：中断后重新运行即可，已完整下载且校验通过的文件会跳过。
# 环境变量 DEST 可指定下载目录（默认当前目录）。

set -u

REPO="wjzhang-hpc/multidomain-core-algorithms"
BASE_URL="https://github.com/$REPO/releases/download"
DEST="${DEST:-.}"

# ---------------- 可修改的发布表 ----------------
# 编号|Release Tag|文件名|SHA256
# 注：09 的实际 Tag 目前是 "09--v2026.12"（多一个连字符），这里按现状填写；
#     若 Release 上的 Tag 改为 09-v2026.12，请同步修改下面这一行。
TABLE='01|01-v2026.12|01-hep-mc-transport-v2026.12.tar.gz|11274e0a312a4726e0bfd8116ec7248da27201814c8ab146062feda117b1f5d4
02|02-v2026.12|02-materials-mdcell-nep-v2026.12.tar.gz|9bf60c718debafd279e3271f50d30cea3aab894a350906b1ff6e7795f8faf751
03|03-v2026.12|03-materials-pwks-cg-v2026.12.tar.gz|583423bc55a13659690d902304661db6ae2f14cd4f385ea6802c2636d7760600
04|04-v2026.12|04-seismic-sem-forward-v2026.12.tar.gz|f2d0bcb00e2d146e2ee8eb66b6a3fcb862a6c1c0c9a2a23cbf813d73ff347958
05|05-v2026.12|05-seismic-fwi-acoustic-v2026.12.tar.gz|6e4c44559965b9164071a3699746c5b950e6db7c25d7edbd92ed24cc09034119
06|06-v2026.12|06-seismic-fwi-gradient-v2026.12.tar.gz|79a37155bc27aef5f565c8786b63c7a16101bf270e931be3ecacbcb3326115e8
07|07-v2026.12|07-ocean-baroclinic-v2026.12.tar.gz|264b52b636ec1f248fb8edc3fb2f3e3d01a84cdb2690ed41c7edcfed91bcf215
08|08-v2026.12|08-ocean-barotropic-v2026.12.tar.gz|3eb8687b40f29b429597f056ccffcc076b9250ca26816d8a69ca11a5b2085d84
09|09--v2026.12|09-atmos-nonhydrostatic-v2026.12.tar.gz|782db56b32852106b68a27f3c75a83777d4c9157cbe49e45cfe86eb2aae3344a'
# -----------------------------------------------

ALL_IDS="01 02 03 04 05 06 07 08 09"

case "${1:-}" in
  -h|--help|help) sed -n '2,8p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
esac

command -v curl >/dev/null || { echo "错误：需要 curl" >&2; exit 2; }
command -v sha256sum >/dev/null || { echo "错误：需要 sha256sum" >&2; exit 2; }

# 解析编号（1 等同于 01）
ids=""
if [ $# -eq 0 ]; then ids="$ALL_IDS"; else
  for a in "$@"; do
    case "$a" in [1-9]) a="0$a" ;; esac
    case " $ALL_IDS " in *" $a "*) ids="$ids $a" ;; *) echo "错误：不认识的编号：$a（可用：$ALL_IDS）" >&2; exit 2 ;; esac
  done
fi

mkdir -p "$DEST" || exit 1
check() { [ -f "$2" ] && [ "$(sha256sum "$2" | cut -d' ' -f1)" = "$1" ]; }

ok=""; bad=""
for id in $ids; do
  line="$(printf '%s\n' "$TABLE" | grep "^$id|")"
  tag="$(printf '%s' "$line" | cut -d'|' -f2)"
  file="$(printf '%s' "$line" | cut -d'|' -f3)"
  sha="$(printf '%s' "$line" | cut -d'|' -f4)"
  out="$DEST/$file"
  url="$BASE_URL/$tag/$file"

  if check "$sha" "$out"; then echo "[$id] 已存在且校验通过，跳过：$out"; ok="$ok $id"; continue; fi

  echo "[$id] 下载 $url"
  if ! curl -L --fail --retry 5 --retry-delay 5 -C - -o "$out" "$url"; then
    echo "[$id] 下载失败（可重新运行本脚本续传）" >&2; bad="$bad $id"; continue
  fi
  if check "$sha" "$out"; then echo "[$id] SHA256 校验通过"; ok="$ok $id"
  else
    echo "[$id] SHA256 不一致：$out（文件已保留，可删除后重新下载）" >&2; bad="$bad $id"
  fi
done

echo "----"
echo "成功：${ok:- 无}"
if [ -n "$bad" ]; then echo "失败：$bad" >&2; exit 1; fi
echo "解包示例：tar -xzf <文件名>，然后按包内 README 构建和运行。"
