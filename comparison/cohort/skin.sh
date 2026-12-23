set -e
for d in s[0-9]*;do if [ -f "$d/window.json" ] && [ ! -s "$d/skin.json" ];then node skin.cjs "$d"; echo "$d"; fi;done
