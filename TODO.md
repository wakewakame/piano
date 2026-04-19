# やること

- https://freepats.zenvoid.org/Piano/acoustic-grand-piano.html の SFZ, WAV, Best quality からピアノの音源をもってくる
- assets/UprightPianoKW-SFZ-20220221/samples/C3vH.wav を vec として取り込む
- fft で解析
- ピアノの音源を sin 波の重ね合わせとその減衰速度のパラメータとしてモデル化
- モデル化した結果を元にピアノの音を再現

# メモ

```
cargo run assets/UprightPianoKW-SFZ-20220221/samples/C3vH.wav a.wav
```
