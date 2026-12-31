#include <juce_audio_processors/juce_audio_processors.h>
#include "Morph.h"

class Metamorph : public juce::AudioProcessor {
public:
    Metamorph() : AudioProcessor(BusesProperties()
          .withInput("Input", juce::AudioChannelSet::stereo(), true)
          .withInput("Sidechain", juce::AudioChannelSet::stereo(), true)
          .withOutput("Output", juce::AudioChannelSet::stereo(), true)) {
        addParameter(morph = new juce::AudioParameterFloat({"morph", 1}, "Morph", 0.0f, 1.0f, 0.5f));
        addParameter(mode = new juce::AudioParameterChoice({"mode", 1}, "Algorithm",
            {"3D Orbit", "Mass Transport", "Partial Glide", "Formant Glide", "DNA Swap", "Contagion", "Melt"}, 1));
        addParameter(gain = new juce::AudioParameterFloat({"gain", 1}, "Output dB", -24.0f, 12.0f, 0.0f));
        addParameter(texture = new juce::AudioParameterFloat({"texture", 1}, "Texture", 0.0f, 1.0f, 0.35f));
    }
    const juce::String getName() const override { return "Metamorph"; }
    bool isBusesLayoutSupported(const BusesLayout& l) const override {
        const auto main = l.getMainOutputChannelSet();
        return main == l.getMainInputChannelSet()
            && (main == juce::AudioChannelSet::mono() || main == juce::AudioChannelSet::stereo());
    }
    void prepareToPlay(double rate, int) override {
        ch.assign(2, mm::Channel());
        t.reset(rate, 0.05);
        t.setCurrentAndTargetValue(*morph);
        setLatencySamples(mm::N);
    }
    void releaseResources() override {}
    void processBlock(juce::AudioBuffer<float>& buf, juce::MidiBuffer&) override {
        juce::ScopedNoDenormals nd;
        auto main = getBusBuffer(buf, true, 0);
        auto side = getBusBuffer(buf, true, 1);
        const int nc = std::min(main.getNumChannels(), 2), ns = side.getNumChannels();
        t.setTargetValue(*morph);
        const float g = juce::Decibels::decibelsToGain(gain->get());
        for (int i = 0; i < buf.getNumSamples(); ++i) {
            const float m = t.getNextValue();
            for (int c = 0; c < nc; ++c) {
                const float s = ns > 0 ? side.getSample(std::min(c, ns - 1), i) : 0.0f;
                main.setSample(c, i, g * ch[c].process(main.getSample(c, i), s, m, mode->getIndex(), texture->get()));
            }
        }
    }
    juce::AudioProcessorEditor* createEditor() override { return new juce::GenericAudioProcessorEditor(*this); }
    bool hasEditor() const override { return true; }
    bool acceptsMidi() const override { return false; }
    bool producesMidi() const override { return false; }
    double getTailLengthSeconds() const override { return 0.1; }
    int getNumPrograms() override { return 1; }
    int getCurrentProgram() override { return 0; }
    void setCurrentProgram(int) override {}
    const juce::String getProgramName(int) override { return {}; }
    void changeProgramName(int, const juce::String&) override {}
    void getStateInformation(juce::MemoryBlock& d) override {
        juce::MemoryOutputStream s(d, false);
        s.writeFloat(*morph); s.writeInt(mode->getIndex()); s.writeFloat(*gain); s.writeFloat(*texture);
    }
    void setStateInformation(const void* data, int size) override {
        juce::MemoryInputStream s(data, (size_t) size, false);
        *morph = s.readFloat(); *mode = s.readInt(); *gain = s.readFloat(); if (! s.isExhausted()) *texture = s.readFloat();
    }
private:
    juce::AudioParameterFloat* morph; juce::AudioParameterFloat* gain; juce::AudioParameterFloat* texture;
    juce::AudioParameterChoice* mode;
    juce::SmoothedValue<float> t;
    std::vector<mm::Channel> ch;
};

juce::AudioProcessor* JUCE_CALLTYPE createPluginFilter() { return new Metamorph(); }
