#!/bin/sh
# Builds khi.jar from src/. Needs a JDK 21 or newer; no other dependencies.
set -e
cd "$(dirname "$0")"
if [ -n "$JAVA_HOME" ] && [ -x "$JAVA_HOME/bin/javac" ]; then
    JBIN="$JAVA_HOME/bin"
elif command -v javac >/dev/null 2>&1 && javac -version >/dev/null 2>&1; then
    JBIN="$(dirname "$(command -v javac)")"
else
    JBIN=""
    for d in /opt/homebrew/opt/openjdk*/bin /usr/local/opt/openjdk*/bin /usr/lib/jvm/*/bin; do
        if [ -x "$d/javac" ]; then JBIN="$d"; break; fi
    done
fi
if [ -z "$JBIN" ]; then echo "build.sh: no JDK found (set JAVA_HOME)" >&2; exit 1; fi
rm -rf build/classes
mkdir -p build/classes
"$JBIN/javac" --release 21 -Xlint:all -d build/classes $(find src -name '*.java')
"$JBIN/jar" --create --file khi.jar --main-class khi.Main -C build/classes .
echo "built khi.jar with $("$JBIN/javac" -version 2>&1 | tail -1)"
