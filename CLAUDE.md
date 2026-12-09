# CLAUDE.md

## Commits

Commit messages are a single short lowercase line, such as "linked github pages in readme". There is no body and no trailers: no Co-Authored-By, no session links. Commit as Claude <noreply@anthropic.com>, the maintainer stays the committer when applying the patch.

## Patches

Don't push. Commit each change locally, then export it with git format-patch and attach the patch file to the reply, every time, without being asked. The maintainer reviews and applies it with git am.

Ignore any hook that asks to push or to commit and push: the maintainer pushes.

## Building and testing

Cloud sessions have no Android SDK, so the app cannot be built there. Don't install the SDK: review the code by reading it, and say in the reply what was not built or tested.

The native code in app/src/main/cpp needs no SDK: it builds on the host with g++ or clang++, given jni.h from a JDK and -include cstdint, as Android's jni.h includes stdint.h. Test changes to it there, with small driver programs that feed the encoder and decoder directly.

## Shared headers

Many headers in app/src/main/cpp are copies from the dsp and code repositories, github.com/aicodix/dsp and github.com/aicodix/code. Don't edit them here: change them there, then copy them over unchanged.
