use std::env;
use std::io;
mod fft;

fn reader_to_iter<'a, R: io::Read>(
    reader: &'a mut hound::WavReader<R>,
) -> impl Iterator<Item = hound::Result<Vec<f32>>> + 'a {
    let channels = reader.spec().channels as usize;
    let mut samples: Box<dyn Iterator<Item = hound::Result<f32>>> =
        match (reader.spec().sample_format, reader.spec().bits_per_sample) {
            (hound::SampleFormat::Int, 16) => Box::new(
                reader
                    .samples::<i16>()
                    .map(|s| Ok(s? as f32 / (1 << 15) as f32)),
            ),
            (hound::SampleFormat::Int, 24) => Box::new(
                reader
                    .samples::<i32>()
                    .map(|s| Ok(s? as f32 / (1 << 23) as f32)),
            ),
            (hound::SampleFormat::Float, 32) => Box::new(reader.samples::<f32>()),
            (format, bits) => panic!(
                "Unsupported format: {:?} bits per sample: {:?}",
                format, bits
            ),
        };
    std::iter::from_fn(move || {
        let chunk: hound::Result<Vec<f32>> = samples.by_ref().take(channels).collect();
        match chunk {
            Ok(c) if c.is_empty() => None,
            _ => Some(chunk),
        }
    })
}

fn main() -> hound::Result<()> {
    let mut args = env::args().skip(1);
    let (input, output) = match (args.next(), args.next()) {
        (Some(input), Some(output)) => (input, output),
        _ => {
            eprintln!("Usage: mux_into_mono <input.wav> <output.wav>");
            std::process::exit(1);
        }
    };

    let mut reader = hound::WavReader::open(input)?;
    let mut writer = hound::WavWriter::create(
        output,
        hound::WavSpec {
            channels: 1,
            sample_format: hound::SampleFormat::Float,
            bits_per_sample: 32,
            sample_rate: reader.spec().sample_rate,
        },
    )?;

    let samples = reader_to_iter(&mut reader);
    for sample in samples {
        let sample = sample?;
        let mono_sample: f32 = sample.iter().sum::<f32>() / (sample.len() as f32);
        writer.write_sample(mono_sample)?;
    }

    Ok(())
}
