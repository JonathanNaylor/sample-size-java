# sample-size

Work out how many participants a study needs. Java 11 or later, no dependencies.

```java
import io.github.jonathannaylor.samplesize.SampleSize;

SampleSize.forProportion(0.95, 0.05, 0.5);        // survey: 385 people
SampleSize.forProportion(0.95, 0.05, 0.5, 1000);  // population of 1,000: 278
SampleSize.perGroupForMeans(0.05, 0.80, 0.5);     // two groups: 64 in each
SampleSize.allowForDropout(64, 0.20);             // recruit 80 to keep 64
```

There are also methods for means, two proportions and correlations. Tests are two-sided and groups are equal in size. The formulas assume simple random sampling.

Written by Jonathan Naylor at [The Academic Papers UK](https://www.theacademicpapers.co.uk/). MIT licence.
